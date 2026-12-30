//! Rebuild sampled affine UV relations in the written 3D curve's parameter units.
//! Retained nonlinear pcurves are not replaced by an unmeasured approximation.
use super::super::{NativeTrim, SampledCheck, TolerantImport};
use super::*;
use crate::geometry_source::{Curve, Geometry};

mod band;
mod fit;

fn interpolate<const N: usize>(a: [f64; N], b: [f64; N], t: f64) -> [f64; N] {
    std::array::from_fn(|i| a[i] + t * (b[i] - a[i]))
}

// First interior Bezier control interpolating samples at 0, 1/3, 2/3, 1.
// Reversing the four samples gives the second interior control.
fn interior<const N: usize>(a: [f64; N], b: [f64; N], c: [f64; N], d: [f64; N]) -> [f64; N] {
    std::array::from_fn(|i| (18. * b[i] - 9. * c[i] - 5. * a[i] + 2. * d[i]) / 6.)
}

fn cubic<const N: usize>([a, p, q, d]: [[f64; N]; 4], t: f64) -> [f64; N] {
    let mid = interpolate(p, q, t);
    interpolate(
        interpolate(interpolate(a, p, t), mid, t),
        interpolate(mid, interpolate(q, d, t), t),
        t,
    )
}

fn distance(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    (0..3).fold(0.0, |distance, axis| {
        libm::hypot(distance, a[axis] - b[axis])
    })
}
/// The parameter confusion a STEP reader applies when it puts an edge's start
/// on the first period of a closed curve: a start this close below a whole
/// period is read as the period's start (OpenCASCADE's `ElCLib::AdjustPeriodic`
/// with `Precision::PConfusion`).
const READER_PARAMETER_CONFUSION: f64 = 1e-9;

/// The whole periods to take from a sampled trace's knots on a circle or
/// ellipse, so that its first knot lies where a STEP reader puts the edge's
/// start: in [0, period), with a start just below one period read as 0.
/// Knots one period away from that range are outside the edge's range on
/// the face, which the reader reports as `InvalidRange`.
fn reader_branch(first: f64, period: f64) -> f64 {
    ((first + READER_PARAMETER_CONFUSION) / period).floor() * period
}

/// Trace points with their knots moved onto the reader's branch of a closed
/// curve's period, unless the move would stop the knots increasing.
fn on_reader_branch(mut points: Points, period: Option<f64>) -> Points {
    let Some(period) = period else {
        return points;
    };
    let shift = reader_branch(points[0].1, period);
    if shift == 0.0 {
        return points;
    }
    let shifted: Vec<_> = points
        .iter()
        .map(|&(uv, knot)| (uv, knot - shift))
        .collect();
    if shifted.windows(2).all(|pair| pair[0].1 < pair[1].1) {
        points = shifted;
    }
    points
}

/// Points of a polygonal trace with their knots.
type Points = Vec<([f64; 2], f64)>;

/// A trace as built: a polygon still to be written, or a curve that is.
enum Trace {
    Polygon(Points),
    Written(u64),
}

/// A polygonal trace cut in two at a parameter. `None` where the parameter is
/// not inside it.
fn cut_at(points: &[([f64; 2], f64)], at: f64) -> Option<[Points; 2]> {
    let next = points.partition_point(|&(_, knot)| knot <= at);
    let (&(a, from), &(b, to)) = (points.get(next.checked_sub(1)?)?, points.get(next)?);
    let middle = (interpolate(a, b, (at - from) / (to - from)), at);
    let mut before = points[..next].to_vec();
    if from < at {
        before.push(middle);
    }
    let after = [&[middle], &points[next..]].concat();
    (before.len() > 1).then_some([before, after])
}

fn number(value: f64) -> Result<Param, Error> {
    let value = Rational::from_f64_exact(value).ok_or_else(|| {
        invalid(
            "import.native-sampling-range",
            "nonfinite native pcurve coordinate",
        )
    })?;
    decimal(&value)
}

fn parameter_kind(
    builder: &Builder<'_>,
    mut entity: u64,
    dec: &mut Decider,
) -> Result<Option<u8>, Error> {
    for _ in 0..32 {
        // Its numbers can be most of a file, and are not needed.
        if builder.parsed.is_spline_curve(entity) {
            return Ok(Some(2));
        }
        match builder.parsed.geometry(entity, dec)? {
            Geometry::Curve(Curve::Line(..)) => return Ok(Some(0)),
            Geometry::Curve(Curve::Circle(..) | Curve::Ellipse(..)) => return Ok(Some(1)),
            Geometry::Curve(
                Curve::SurfaceCurve(parent, ..)
                | Curve::Replica(parent, _)
                | Curve::Offset3d(parent, ..),
            ) => entity = parent,
            _ => return Ok(None),
        }
    }
    Err(invalid(
        "import.tolerant-broken-reference",
        "cyclic pcurve basis wrappers",
    ))
}

pub(super) struct Writer<'a> {
    import: &'a TolerantImport,
    context: Option<u64>,
    checks: Vec<SampledCheck>,
    bases: BTreeMap<u64, u64>,
    bands: BTreeMap<String, band::Band>,
    // The traces of each face of the body, and the faces asked of [`Self::over_a_start`].
    faces: BTreeMap<&'a str, Vec<&'a NativeTrim>>,
    over_a_start: BTreeMap<String, bool>,
    /// What each face on a turned ball is written on ([`balls`]).
    pub(super) balls: BTreeMap<String, u64>,
}

impl<'a> Writer<'a> {
    pub(super) fn new(import: &'a TolerantImport) -> Self {
        Self {
            import,
            context: None,
            checks: Vec::new(),
            bases: BTreeMap::new(),
            bands: BTreeMap::new(),
            faces: BTreeMap::new(),
            over_a_start: BTreeMap::new(),
            balls: BTreeMap::new(),
        }
    }
    /// Goes on to the next body, whose edges have these traces.
    pub(super) fn start_body(&mut self, trims: impl Iterator<Item = &'a NativeTrim>) {
        self.faces.clear();
        for trim in trims {
            self.faces.entry(&trim.face).or_default().push(trim);
        }
    }
    pub(super) fn into_checks(self) -> Vec<SampledCheck> {
        self.checks
    }

    fn spline(
        &mut self,
        builder: &mut Builder<'_>,
        surface_id: u64,
        points: impl ExactSizeIterator<Item = ([f64; 2], f64)>,
    ) -> Result<u64, Error> {
        let count = points.len();
        let mut controls = Vec::with_capacity(count);
        let mut knots = Vec::with_capacity(count);
        let mut multiplicities = Vec::with_capacity(count);
        let mut previous = None;
        for (index, (uv, parameter)) in points.enumerate() {
            if !parameter.is_finite() || previous.is_some_and(|value| parameter <= value) {
                return Err(invalid(
                    "import.native-trace-parameter-order",
                    "reconstructed trace knots must increase",
                ));
            }
            previous = Some(parameter);
            let coordinates = uv.into_iter().map(number).collect::<Result<Vec<_>, _>>()?;
            controls
                .push(builder.add("CARTESIAN_POINT", vec![text(""), Param::List(coordinates)])?);
            knots.push(number(parameter)?);
            multiplicities.push(Param::Number(
                if index == 0 || index + 1 == count {
                    "2"
                } else {
                    "1"
                }
                .into(),
            ));
        }
        let spline = builder.add(
            "B_SPLINE_CURVE_WITH_KNOTS",
            vec![
                text(""),
                Param::Number("1".into()),
                references(controls),
                Param::Enum("UNSPECIFIED".into()),
                Param::Enum("U".into()),
                Param::Enum("U".into()),
                Param::List(multiplicities),
                Param::List(knots),
                Param::Enum("UNSPECIFIED".into()),
            ],
        )?;
        self.wrap(builder, surface_id, spline)
    }

    fn wrap(
        &mut self,
        builder: &mut Builder<'_>,
        surface_id: u64,
        spline: u64,
    ) -> Result<u64, Error> {
        self.labelled(builder, surface_id, spline, "reconstructed native trace")
    }

    fn labelled(
        &mut self,
        builder: &mut Builder<'_>,
        surface_id: u64,
        spline: u64,
        label: &str,
    ) -> Result<u64, Error> {
        let context = match self.context {
            Some(context) => context,
            None => {
                let context = builder.complex(vec![
                    (
                        "GEOMETRIC_REPRESENTATION_CONTEXT".into(),
                        vec![Param::Number("2".into())],
                    ),
                    ("PARAMETRIC_REPRESENTATION_CONTEXT".into(), vec![]),
                    ("REPRESENTATION_CONTEXT".into(), vec![text(""), text("")]),
                ])?;
                self.context = Some(context);
                context
            }
        };
        let representation = builder.add(
            "DEFINITIONAL_REPRESENTATION",
            vec![text(""), references([spline]), reference_to(context)],
        )?;
        builder.add(
            "PCURVE",
            vec![
                text(label),
                reference_to(surface_id),
                reference_to(representation),
            ],
        )
    }

    fn conic(
        &mut self,
        builder: &mut Builder<'_>,
        surface: u64,
        centre: [f64; 2],
        axes: [[f64; 2]; 2],
        radii: [f64; 2],
    ) -> Result<u64, Error> {
        let coordinates = |builder: &mut Builder<'_>, kind, values: [f64; 2]| {
            builder.add(
                kind,
                vec![
                    text(""),
                    Param::List(values.into_iter().map(number).collect::<Result<_, _>>()?),
                ],
            )
        };
        let zero = coordinates(builder, "CARTESIAN_POINT", [0.0; 2])?;
        let unit_x = coordinates(builder, "DIRECTION", [1.0, 0.0])?;
        let placement = builder.add(
            "AXIS2_PLACEMENT_2D",
            vec![text(""), reference_to(zero), reference_to(unit_x)],
        )?;
        let ellipse = builder.add(
            "ELLIPSE",
            vec![
                text(""),
                reference_to(placement),
                number(radii[0])?,
                number(radii[1])?,
            ],
        )?;
        let origin = coordinates(builder, "CARTESIAN_POINT", centre)?;
        let x = coordinates(builder, "DIRECTION", axes[0])?;
        let y = coordinates(builder, "DIRECTION", axes[1])?;
        let transform = builder.add(
            "CARTESIAN_TRANSFORMATION_OPERATOR_2D",
            vec![
                text(""),
                reference_to(x),
                reference_to(y),
                reference_to(origin),
                number(1.0)?,
            ],
        )?;
        let curve = builder.add(
            "CURVE_REPLICA",
            vec![text(""), reference_to(ellipse), reference_to(transform)],
        )?;
        self.wrap(builder, surface, curve)
    }

    fn projected(
        &mut self,
        builder: &mut Builder<'_>,
        surface: u64,
        trace: &super::super::ProjectedTrace,
    ) -> Result<u64, Error> {
        let (source_curve, uv_controls) = match trace {
            super::super::ProjectedTrace::Spline {
                source_curve,
                controls,
            } => (source_curve, controls),
            super::super::ProjectedTrace::Conic {
                centre,
                axes,
                radii,
            } => {
                return self.conic(builder, surface, *centre, *axes, *radii);
            }
        };
        let mut controls = Vec::with_capacity(uv_controls.len());
        for control in uv_controls {
            controls.push(builder.add(
                "CARTESIAN_POINT",
                vec![text(""),
                Param::List(control.iter().map(|value| number(*value)).collect::<Result<_, _>>()?)],
            )?);
        }
        let mut entity = builder
            .parsed
            .source_graph()
            .get(source_curve)
            .ok_or_else(|| {
                invalid(
                    "import.tolerant-broken-reference",
                    "projected spline source is missing",
                )
            })?
            .clone();
        let complex = entity.parts.len() > 1;
        let mut replaced = 0;
        for (kind, parameters) in &mut entity.parts {
            for parameter in parameters.iter_mut() {
                if let Param::List(values) = parameter
                    && values.len() == controls.len()
                    && values.iter().all(|value| matches!(value, Param::Ref(_)))
                {
                    *values = controls
                        .iter()
                        .copied()
                        .map(reference_to)
                        .collect::<Vec<_>>();
                    replaced += 1;
                }
            }
            if kind == "B_SPLINE_CURVE" {
                let count = parameters.len();
                parameters[count - 2] = Param::Enum("U".into());
                parameters[count - 1] = Param::Enum("U".into());
            } else if !complex && kind == "B_SPLINE_CURVE_WITH_KNOTS" {
                parameters[4] = Param::Enum("U".into());
                parameters[5] = Param::Enum("U".into());
            }
        }
        if replaced != 1 {
            return Err(invalid(
                "import.native-projected-controls",
                "one source B-spline control array is required",
            ));
        }
        let curve = builder.complex(entity.parts)?;
        self.wrap(builder, surface, curve)
    }

    /// The factor from the reader's parameter of a 3D curve to the written
    /// curve's parameter units.
    fn parameter_scale(
        &self,
        builder: &Builder<'_>,
        original: u64,
        trim: &NativeTrim,
        dec: &mut Decider,
    ) -> Result<f64, Error> {
        let first = trim.samples.first().expect("finite trace");
        let last = trim.samples.last().expect("finite trace");
        let width = last.curve.parameters[0] - first.curve.parameters[0];
        let kind = if builder.changes.contains_key(&original) {
            Some(2)
        } else {
            parameter_kind(builder, original, dec)?
        };
        Ok(match kind {
            Some(0) => {
                let curve = self.import.native_curve(original).ok_or_else(|| {
                    invalid(
                        "import.native-trace-parameter-map",
                        "native line carrier is missing",
                    )
                })?;
                let a = curve.sample(first.curve, dec)?;
                let b = curve.sample(last.curve, dec)?;
                distance(&a.point_mm, &b.point_mm) / width.abs()
            }
            Some(1) => self.import.source_unit_factors()[1],
            Some(2) => 1.0,
            _ => {
                return Err(invalid(
                    "import.native-trace-parameter-map",
                    "source composite parameter conversion is not established",
                ));
            }
        })
    }

    /// The period, in written parameter units, of an edge's 3D curve that a
    /// STEP reader trims by its vertices on a circle or ellipse.
    fn written_period(
        &self,
        builder: &Builder<'_>,
        original: u64,
        scale: f64,
        dec: &mut Decider,
    ) -> Result<Option<f64>, Error> {
        if builder.changes.contains_key(&original)
            || parameter_kind(builder, original, dec)? != Some(1)
        {
            return Ok(None);
        }
        Ok(self
            .import
            .native_curve(original)
            .map(|curve| curve.angular_period() * scale)
            .filter(|period| period.is_finite() && *period > 0.0))
    }

    /// A point inside a closed circle or ellipse edge, to cut it at, and its
    /// written parameter. A reader takes a half's parameters from its two
    /// vertices, each half's start in `[0, period)`, so both halves stay on
    /// the traces written for them only where the cut comes before the
    /// period's end. `None` where the edge starts too close to that end.
    pub(super) fn middle(
        &self,
        builder: &Builder<'_>,
        original: u64,
        trim: &NativeTrim,
        dec: &mut Decider,
    ) -> Result<Option<(Vec3, f64)>, Error> {
        let scale = self.import.source_unit_factors()[1];
        let Some(curve) = self.import.native_curve(original) else {
            return Ok(None);
        };
        if self
            .written_period(builder, original, scale, dec)?
            .is_none()
        {
            return Ok(None);
        }
        let period = curve.angular_period();
        let [first, last] = [trim.samples.first(), trim.samples.last()]
            .map(|sample| sample.expect("finite trace").curve.parameters[0]);
        if ((last - first).abs() / period - 1.).abs() > 1e-8 {
            return Ok(None);
        }
        let start = first.min(last);
        let start = (start - reader_branch(start, period)).max(0.);
        if period - start < 1e-3 * period {
            return Ok(None);
        }
        let middle = 0.5 * (start + period);
        let point = curve.sample(curve.location(middle)?, dec)?;
        Ok(point
            .point_mm
            .map(Rational::from_f64_exact)
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .and_then(|point| point.try_into().ok())
            .map(|point| (point, middle * scale)))
    }

    /// The end of a closed edge's trace that goes once round a periodic
    /// surface, moved onto exactly one period from the trace's start. Both
    /// ends come from the one vertex but are projected separately, so they
    /// can miss the period by about 1e-8; a STEP reader that heals the face
    /// then reads the band between two such loops as two faces of zero
    /// height. The move is kept only where the surface at the moved end
    /// stays within the edge tolerance of the 3D curve's end.
    fn whole_turn_end(
        &self,
        edge: &super::super::super::TolerantEdge,
        original: u64,
        surface_id: u64,
        trim: &NativeTrim,
        dec: &mut Decider,
    ) -> Result<Option<[f64; 2]>, Error> {
        if edge.vertices[0] != edge.vertices[1] || trim.samples.len() < 2 {
            return Ok(None);
        }
        let (Some(curve), Some(surface)) = (
            self.import.native_curve(original),
            self.import.native_surface(surface_id),
        ) else {
            return Ok(None);
        };
        let first = trim
            .samples
            .first()
            .expect("closed trace")
            .surface
            .parameters;
        let last = trim.samples.last().expect("closed trace");
        let mut end = last.surface.parameters;
        let mut moved = false;
        for (axis, period) in surface.periods().into_iter().enumerate() {
            let Some(period) = period else {
                continue;
            };
            let turns = (end[axis] - first[axis]) / period;
            if (0.5..1.5).contains(&turns.abs()) {
                let exact = first[axis] + turns.signum() * period;
                moved |= exact.to_bits() != end[axis].to_bits();
                end[axis] = exact;
            }
        }
        if !moved {
            return Ok(None);
        }
        let Ok(location) = surface.location(end) else {
            return Ok(None);
        };
        let actual = match surface.sample(location, dec) {
            Ok(sample) => sample,
            Err(error) if super::super::super::native::control(&error) => return Err(error),
            Err(_) => return Ok(None),
        };
        let source = curve.sample(last.curve, dec)?;
        let residual = distance(&source.point_mm, &actual.point_mm)
            + source.uncertainty_mm
            + actual.uncertainty_mm;
        let measured = Rational::from_f64_exact(residual + 16.0 * f64::EPSILON * residual.max(1.0))
            .ok_or_else(|| invalid("import.native-sampling-range", "nonfinite pcurve residual"))?;
        Ok((measured <= *edge.tolerance_mm()).then_some(end))
    }

    /// Both ends of a closed edge's trace that goes once round in the first
    /// parameter, on one latitude. They come from the one vertex but are
    /// projected separately, and where they differ by as little as 1e-14 a
    /// reader can find the face's wire crossing itself where other traces
    /// meet the vertex. The latitude is the one at which the traces beside it
    /// in its boundary meet the vertex. With no such trace, it is the sampled
    /// one nearer the surface foot point of the curve's start. A band's rims
    /// are left to the band.
    fn level_whole_turn(
        &mut self,
        edge: &super::super::super::TolerantEdge,
        original: u64,
        surface_id: u64,
        trim: &NativeTrim,
        end: Option<[f64; 2]>,
        dec: &mut Decider,
    ) -> Result<Option<[[f64; 2]; 2]>, Error> {
        if edge.vertices[0] != edge.vertices[1]
            || trim.samples.len() < 2
            || self.bands.contains_key(&trim.face)
        {
            return Ok(None);
        }
        let first = trim.samples[0].surface.parameters;
        let last = end.unwrap_or(
            trim.samples
                .last()
                .expect("closed trace")
                .surface
                .parameters,
        );
        if !one_latitude(first[1], last[1]) {
            return Ok(None);
        }
        let import = self.import;
        let Some(surface) = import.native_surface(surface_id) else {
            return Ok(None);
        };
        let Some(period) = surface.periods()[0] else {
            return Ok(None);
        };
        if ((last[0] - first[0]).abs() / period - 1.).abs() > 1e-8 {
            return Ok(None);
        }
        let met = met_latitude(self.face_trims(&trim.face), trim, period)
            .filter(|&latitude| one_latitude(first[1], latitude));
        if let Some(latitude) = met {
            let level = [first[1], last[1]].map(f64::to_bits) == [latitude.to_bits(); 2];
            return Ok((!level).then_some([[first[0], latitude], [last[0], latitude]]));
        }
        if first[1].to_bits() == last[1].to_bits() {
            return Ok(None);
        }
        let Some((foot, _, _)) = self.rim_foot(surface, original, trim, first, period, dec)? else {
            return Ok(None);
        };
        Ok(kept_latitude(first[1], last[1], foot[1])
            .map(|latitude| [[first[0], latitude], [last[0], latitude]]))
    }

    /// The source PCURVE at the parameter of its 3D curve, as the gap rule
    /// for imports made it (decision Q9): a B-spline with its knots in the
    /// written 3D curve's parameter units.
    fn reparametrised(
        &mut self,
        builder: &mut Builder<'_>,
        original: u64,
        surface_id: u64,
        trim: &NativeTrim,
        copy: &super::super::ReparametrisedTrace,
        dec: &mut Decider,
    ) -> Result<u64, Error> {
        let scale = self.parameter_scale(builder, original, trim, dec)?;
        let offset = self
            .bands
            .get(&trim.face)
            .map_or(0., |band| band.offset(trim.boundary));
        let mut controls = Vec::with_capacity(copy.controls.len());
        for uv in &copy.controls {
            let coordinates = vec![number(uv[0] + offset)?, number(uv[1])?];
            controls
                .push(builder.add("CARTESIAN_POINT", vec![text(""), Param::List(coordinates)])?);
        }
        let mut knots: Vec<Param> = Vec::new();
        let mut multiplicities: Vec<usize> = Vec::new();
        let shift = self
            .written_period(builder, original, scale, dec)?
            .map_or(0., |period| reader_branch(copy.knots[0] * scale, period));
        let shift = if shift != 0.
            && copy
                .knots
                .windows(2)
                .any(|pair| pair[0] < pair[1] && pair[0] * scale - shift >= pair[1] * scale - shift)
        {
            0.
        } else {
            shift
        };
        let mut previous = None;
        for knot in &copy.knots {
            if previous == Some(*knot) {
                *multiplicities.last_mut().expect("a counted knot") += 1;
            } else {
                knots.push(number(knot * scale - shift)?);
                multiplicities.push(1);
                previous = Some(*knot);
            }
        }
        let spline = builder.add(
            "B_SPLINE_CURVE_WITH_KNOTS",
            vec![
                text(""),
                Param::number(&copy.degree.to_string()),
                references(controls),
                Param::Enum("UNSPECIFIED".into()),
                Param::Enum("U".into()),
                Param::Enum("U".into()),
                Param::List(
                    multiplicities
                        .into_iter()
                        .map(|count| Param::number(&count.to_string()))
                        .collect(),
                ),
                Param::List(knots),
                Param::Enum("UNSPECIFIED".into()),
            ],
        )?;
        self.labelled(
            builder,
            surface_id,
            spline,
            "source trace in the parameter of its 3D curve",
        )
    }

    fn reconstructed(
        &self,
        builder: &Builder<'_>,
        original: u64,
        trim: &NativeTrim,
        ends: [Option<[f64; 2]>; 2],
        dec: &mut Decider,
    ) -> Result<Points, Error> {
        let first = trim.samples.first().expect("finite trace");
        let last = trim.samples.last().expect("finite trace");
        let width = last.curve.parameters[0] - first.curve.parameters[0];
        let scale = self.parameter_scale(builder, original, trim, dec)?;
        let reverse = width < 0.0;
        let offset = self
            .bands
            .get(&trim.face)
            .map_or(0., |band| band.offset(trim.boundary));
        let count = trim.samples.len();
        let corner = self.band_corner(trim);
        let points = (0..count)
            .map(|index| {
                let index = if reverse { count - 1 - index } else { index };
                let sample = &trim.samples[index];
                let shifted = |uv: [f64; 2]| [uv[0] + offset, uv[1]];
                let uv = match (corner, ends) {
                    (Some([first, _]), _) if index == 0 => first,
                    (Some([_, last]), _) if index + 1 == count => last,
                    (None, [Some(first), _]) if index == 0 => shifted(first),
                    (None, [_, Some(end)]) if index + 1 == count => shifted(end),
                    _ => shifted(sample.surface.parameters),
                };
                (uv, sample.curve.parameters[0] * scale)
            })
            .collect();
        let period = self.written_period(builder, original, scale, dec)?;
        Ok(on_reader_branch(points, period))
    }

    /// A band rim's trace ends as written, where the band moved them onto the
    /// latitude of the foot point its cut starts from.
    fn band_corner(&self, trim: &NativeTrim) -> Option<[[f64; 2]; 2]> {
        self.bands
            .get(&trim.face)
            .and_then(|band| band.corner(trim.boundary))
    }

    fn basis_curve(
        &mut self,
        builder: &mut Builder<'_>,
        original: u64,
        depth: usize,
        dec: &mut Decider,
    ) -> Result<u64, Error> {
        if let Some(&basis) = self.bases.get(&original) {
            return Ok(basis);
        }
        if depth > crate::geometry_source::rules::NESTED {
            return Err(invalid(
                "import.tolerant-broken-reference",
                "cyclic or excessive curve wrappers",
            ));
        }
        // A spline holds no other curve.
        if !builder.parsed.source_graph().contains_key(&original)
            || builder.parsed.is_spline_curve(original)
        {
            return Ok(original);
        }
        let mut replacements = Vec::new();
        let basis = match builder.parsed.geometry(original, dec)? {
            Geometry::Curve(Curve::SurfaceCurve(parent, ..)) => {
                self.basis_curve(builder, parent, depth + 1, dec)?
            }
            Geometry::Curve(
                Curve::Replica(parent, _)
                | Curve::Offset3d(parent, ..)
                | Curve::Trimmed(parent, ..),
            )
            | Geometry::CompositeSegment(_, _, parent) => {
                let basis = self.basis_curve(builder, parent, depth + 1, dec)?;
                if basis != parent {
                    replacements.push((parent, basis));
                }
                original
            }
            Geometry::Curve(Curve::Composite(segments, _)) => {
                for segment in segments {
                    let basis = self.basis_curve(builder, segment, depth + 1, dec)?;
                    if basis != segment {
                        replacements.push((segment, basis));
                    }
                }
                original
            }
            _ => original,
        };
        let basis = if replacements.is_empty() {
            basis
        } else {
            fn rebind(value: &mut Param, replacements: &[(u64, u64)]) {
                match value {
                    Param::Ref(id) => {
                        if let Some((_, replacement)) =
                            replacements.iter().find(|(source, _)| *source == *id)
                        {
                            *id = *replacement;
                        }
                    }
                    value => {
                        if let Some(values) = value.inner_mut() {
                            for value in values {
                                rebind(value, replacements);
                            }
                        }
                    }
                }
            }
            let mut value = builder.parsed.source_graph()[&original].clone();
            for (_, parameters) in &mut value.parts {
                for parameter in parameters {
                    rebind(parameter, &replacements);
                }
            }
            builder.complex(value.parts)?
        };
        self.bases.insert(original, basis);
        Ok(basis)
    }

    /// The path on a face of an edge that was drawn anew between its corners: a line, or
    /// an arc of a ball's meridian. Either is straight in the parameters.
    fn drawn(
        &mut self,
        builder: &mut Builder<'_>,
        edge: &super::super::super::TolerantEdge,
        surface_id: u64,
        trim: &NativeTrim,
        dec: &mut Decider,
    ) -> Result<Option<u64>, Error> {
        use catallax_shapes::binary64::vector::{add, cross, dot, scaled as scale, sub, unit};
        let Some(surface) = self.import.native_surface(surface_id) else {
            return Ok(None);
        };
        let place = |uv: [f64; 2], dec: &mut Decider| {
            let location = surface.location(uv)?;
            Ok::<_, Error>(surface.sample(location, dec)?.point_mm)
        };
        let mut ends = [trim.samples.first(), trim.samples.last()]
            .map(|sample| sample.expect("admitted native trim").surface.parameters);
        let first = place(ends[0], dec)?;
        let last = place(ends[1], dec)?;
        let triple = |v: &crate::Vec3| v.each_ref().map(Rational::to_f64_nearest);
        // Places along the curve, and the parameter that a reader gives each: the length
        // of a line, in millimetres, and the angle of an arc.
        let (at, long): (Box<dyn Fn(f64) -> [f64; 3]>, f64) = match &edge.curve {
            crate::Curve::Line(origin, way) => {
                let (origin, way) = (triple(origin), triple(way));
                let long = dot(way, way).sqrt();
                let long = if edge.curve_same_sense { long } else { -long };
                let Some(way) = unit(way) else {
                    return Ok(None);
                };
                (Box::new(move |t| add(origin, scale(way, t))), long)
            }
            crate::Curve::Circle(frame, radius) => {
                let (Some(x), Some(z)) = (unit(triple(&frame.ref_dir)), unit(triple(&frame.axis)))
                else {
                    return Ok(None);
                };
                let (origin, y) = (triple(&frame.origin), cross(z, x));
                let radius = radius.to_f64_nearest();
                let angle = |p: [f64; 3]| {
                    let out = sub(p, origin);
                    libm::atan2(dot(out, y), dot(out, x))
                };
                let long = angle(first).max(angle(last));
                let on = move |t: f64| {
                    let (s, c) = libm::sincos(t);
                    add(origin, scale(add(scale(x, c), scale(y, s)), radius))
                };
                (Box::new(on), long)
            }
            _ => return Ok(None),
        };
        if distance(&first, &at(0.0)) > distance(&first, &at(long)) {
            ends.reverse();
        }
        // The end at a tip or a pole has any angle. The path has the one it comes by.
        for (own, other) in [(0, 1), (1, 0)] {
            let turned = [ends[other][0], ends[own][1]];
            let gap = distance(&place(ends[own], dec)?, &place(turned, dec)?);
            if gap <= 1e-9 {
                ends[own] = turned;
            }
        }
        const PLACES: u8 = 16;
        let mut maximum: f64 = 0.0;
        for k in 0..=PLACES {
            dec.charge_work(1)?;
            let part = f64::from(k) / f64::from(PLACES);
            let on = place(interpolate(ends[0], ends[1], part), dec)?;
            maximum = maximum.max(distance(&on, &at(part * long)));
        }
        if maximum > edge.tolerance_mm().to_f64_nearest().max(1e-7) {
            return Ok(None);
        }
        let mut points = vec![(ends[0], 0.0), (ends[1], long)];
        if long < 0.0 {
            points.reverse();
        }
        self.checks.push(SampledCheck {
            body: trim.body.clone(),
            scope: format!("{}:{}", trim.face, edge.name),
            check: "export.drawn-uv-sampled-correspondence",
            samples: usize::from(PLACES) + 1,
            maximum_residual_mm: maximum,
            converged: usize::from(PLACES) + 1,
        });
        Ok(Some(self.spline(
            builder,
            surface_id,
            points.into_iter(),
        )?))
    }

    fn affine(
        &mut self,
        builder: &Builder<'_>,
        edge: &super::super::super::TolerantEdge,
        original: u64,
        surface_id: u64,
        trim: &NativeTrim,
        dec: &mut Decider,
    ) -> Result<Option<Points>, Error> {
        let end = self.whole_turn_end(edge, original, surface_id, trim, dec)?;
        let import = self.import;
        let Some(curve) = import.native_curve(original) else {
            return Ok(None);
        };
        let Some(surface) = import.native_surface(surface_id) else {
            return Ok(None);
        };
        let Some(kind) = parameter_kind(builder, original, dec)? else {
            return Ok(None);
        };
        let first = trim.samples.first().expect("admitted native trim");
        let last = trim.samples.last().expect("admitted native trim");
        let mut start_uv = first.surface.parameters;
        let mut end_uv = end.unwrap_or(last.surface.parameters);
        if let Some([a, b]) = self.level_whole_turn(edge, original, surface_id, trim, end, dec)? {
            [start_uv, end_uv] = [a, b];
        }
        if let Some(limits) = self.bands.get(&trim.face).and_then(|band| band.bounded_u) {
            [start_uv[0], end_uv[0]] = limits[trim.boundary];
        }
        let offset = self
            .bands
            .get(&trim.face)
            .map_or(0., |band| band.offset(trim.boundary));
        let corner = self.band_corner(trim);
        if let Some(corner) = corner {
            [start_uv, end_uv] = corner.map(|uv| [uv[0] - offset, uv[1]]);
        }
        let t0 = first.curve.parameters[0];
        let t1 = last.curve.parameters[0];
        let width = t1 - t0;
        if width == 0.0 || !width.is_finite() {
            return Ok(None);
        }
        let start = curve.sample(first.curve, dec)?;
        let end = curve.sample(last.curve, dec)?;
        let scale = match kind {
            0 => distance(&start.point_mm, &end.point_mm) / width.abs(),
            1 => import.source_unit_factors()[1],
            _ => 1.0,
        };
        if scale <= 0.0 || !scale.is_finite() {
            return Ok(None);
        }
        let mut maximum: f64 = 0.0;
        for (index, sample) in trim.samples.iter().enumerate() {
            dec.charge_work(1)?;
            let fraction = (sample.curve.parameters[0] - t0) / width;
            let uv = interpolate(start_uv, end_uv, fraction);
            let Ok(location) = surface.location(uv) else {
                return Ok(None);
            };
            let actual = match surface.sample(location, dec) {
                Ok(sample) => sample,
                Err(error) if super::super::super::native::control(&error) => return Err(error),
                Err(_) => return Ok(None),
            };
            let source = if index == 0 {
                start
            } else if index + 1 == trim.samples.len() {
                end
            } else {
                curve.sample(sample.curve, dec)?
            };
            let residual = distance(&source.point_mm, &actual.point_mm)
                + source.uncertainty_mm
                + actual.uncertainty_mm;
            maximum = maximum.max(residual + 16.0 * f64::EPSILON * residual.max(1.0));
            let measured = Rational::from_f64_exact(maximum).ok_or_else(|| {
                invalid("import.native-sampling-range", "nonfinite pcurve residual")
            })?;
            if measured > *edge.tolerance_mm() {
                return Ok(None);
            }
        }
        let mut endpoints = vec![(start_uv, t0 * scale), (end_uv, t1 * scale)];
        for (uv, _) in &mut endpoints {
            uv[0] += offset;
        }
        if let Some(corner) = corner {
            endpoints[0].0 = corner[0];
            endpoints[1].0 = corner[1];
        }
        if t1 < t0 {
            endpoints.reverse();
        }
        let period = self.written_period(builder, original, scale, dec)?;
        self.checks.push(SampledCheck {
            body: trim.body.clone(),
            scope: format!("{}:{}", trim.face, edge.name),
            check: "export.affine-native-uv-sampled-correspondence",
            samples: trim.samples.len(),
            maximum_residual_mm: maximum,
            converged: trim.samples.len(),
        });
        Ok(Some(on_reader_branch(endpoints, period)))
    }

    /// Whether the boundary of a face cannot be drawn in its parameters: two edges part
    /// beside a pole ([`parts_at_a_pole`]), or one passes the start of a surface that closes and
    /// does not repeat. Its two sides are at either limit there, and no curve
    /// inside the limits joins them. A reader may put the whole face on one
    /// side or go on past the limit, so it finds every trace of the face
    /// itself.
    fn over_a_start(
        &mut self,
        builder: &Builder<'_>,
        face: &str,
        surface: u64,
        dec: &mut Decider,
    ) -> Result<bool, Error> {
        if let Some(over) = self.over_a_start.get(face) {
            return Ok(*over);
        }
        let import = self.import;
        let mut over = false;
        if let Some(surface) = import.native_surface(surface) {
            let trims = self.face_trims(face);
            for trim in trims {
                let edge = (trim.edge.strip_prefix('#')).and_then(|id| id.parse().ok());
                let curve = match edge {
                    Some(edge) => match builder.parsed.topology(edge, dec)? {
                        crate::geometry_source::Topology::Edge { curve, .. } => curve,
                        _ => None,
                    },
                    None => None,
                };
                let curve = curve.and_then(|curve| import.native_curve(curve));
                over |= passes_a_start(surface, curve, trim, dec)?;
            }
            over = over || parts_at_a_pole(surface, trims, dec)?;
        }
        self.over_a_start.insert(face.to_owned(), over);
        Ok(over)
    }

    /// The traces of a face of the body.
    fn face_trims(&self, face: &str) -> &[&'a NativeTrim] {
        self.faces.get(face).map_or(&[], Vec::as_slice)
    }

    /// The curves of an edge with its traces, one for the whole edge or two in
    /// the order of its parameter where it is cut at `cut`. A reader finds an
    /// end of a half by projecting it to the half's trace. A trace once round
    /// a surface has its first and last points in one place, so each half gets
    /// its own part of it. A trace that is no polygon serves both.
    pub(super) fn edge_geometry(
        &mut self,
        builder: &mut Builder<'_>,
        edge: &super::super::super::TolerantEdge,
        original: u64,
        trims: &[&NativeTrim],
        cut: Option<f64>,
        dec: &mut Decider,
    ) -> Result<Vec<u64>, Error> {
        // Each emitted topology edge belongs to one body and only its uses.
        if trims.len() > 2 {
            return Err(invalid(
                "import.tolerant-non-manifold",
                "one body's edge has more than two pcurve associations",
            ));
        }
        let mut associated = vec![Vec::new(); 1 + usize::from(cut.is_some())];
        let mut surfaces = Vec::with_capacity(trims.len());
        let mut all_pcurves = true;
        for trim in trims {
            if let Some(&ball) = self.balls.get(&trim.face) {
                surfaces.push(ball);
                for half in &mut associated {
                    half.push(ball);
                }
                all_pcurves = false;
                continue;
            }
            let Some(surface) = builder.source_surface(&trim.face, dec)? else {
                continue;
            };
            surfaces.push(surface);
            let curve = if self.over_a_start(builder, &trim.face, surface, dec)? {
                None
            } else if edge.redrawn {
                self.drawn(builder, edge, surface, trim, dec)?
                    .map(Trace::Written)
            } else if let Some(projected) = &trim.projected {
                Some(Trace::Written(self.projected(builder, surface, projected)?))
            } else if let Some(copy) = &trim.reparametrised {
                Some(Trace::Written(self.reparametrised(
                    builder, original, surface, trim, copy, dec,
                )?))
            } else if trim.reconstructed {
                let end = self.whole_turn_end(edge, original, surface, trim, dec)?;
                let ends = match self.level_whole_turn(edge, original, surface, trim, end, dec)? {
                    Some([first, last]) => [Some(first), Some(last)],
                    None => [None, end],
                };
                Some(Trace::Polygon(
                    self.reconstructed(builder, original, trim, ends, dec)?,
                ))
            } else {
                match self.affine(builder, edge, original, surface, trim, dec)? {
                    None if trim.source_pcurve.is_none() => self
                        .fitted(builder, edge, original, surface, trim, dec)?
                        .map(Trace::Written),
                    other => other.map(Trace::Polygon),
                }
            };
            let whole = match curve {
                Some(Trace::Polygon(points)) => {
                    if let Some(halves) = cut.and_then(|at| cut_at(&points, at)) {
                        for (half, points) in associated.iter_mut().zip(halves) {
                            half.push(self.spline(builder, surface, points.into_iter())?);
                        }
                        continue;
                    }
                    self.spline(builder, surface, points.into_iter())?
                }
                Some(Trace::Written(curve)) => curve,
                None => trim.source_pcurve.unwrap_or_else(|| {
                    all_pcurves = false;
                    surface
                }),
            };
            for half in &mut associated {
                half.push(whole);
            }
        }
        let basis = self.basis_curve(builder, original, 0, dec)?;
        let seam = all_pcurves
            && trims.len() == 2
            && trims[0].face == trims[1].face
            && surfaces.len() == 2
            && surfaces[0] == surfaces[1];
        associated
            .into_iter()
            .map(|associated| {
                if associated.is_empty() {
                    return Ok(basis);
                }
                builder.add(
                    if seam { "SEAM_CURVE" } else { "SURFACE_CURVE" },
                    vec![
                        text("native sampled UV"),
                        reference_to(basis),
                        references(associated),
                        Param::Enum("CURVE_3D".into()),
                    ],
                )
            })
            .collect()
    }
}

/// Whether a trace passes the start of a surface that closes and does not repeat: whether
/// two places of its edge, however near, are at either limit. Beside a pole a parameter
/// goes most of the way round between two stations and passes no start, which places
/// between the two tell.
fn passes_a_start(
    surface: &crate::tolerant::native::NativeSurface,
    curve: Option<&crate::tolerant::native::NativeCurve>,
    trim: &NativeTrim,
    dec: &mut Decider,
) -> Result<bool, Error> {
    for axis in 0..2 {
        if surface.periods()[axis].is_some() {
            continue;
        }
        let Some([low, high]) = surface.limits()[axis] else {
            continue;
        };
        let apart = |a: [f64; 2], b: [f64; 2]| (b[axis] - a[axis]).abs() > 0.5 * (high - low);
        for pair in trim.samples.windows(2) {
            let [mut a, mut b] =
                [0, 1].map(|at| (pair[at].curve.parameters[0], pair[at].surface.parameters));
            if !apart(a.1, b.1) {
                continue;
            }
            let Some(curve) = curve.map(|curve| curve.binary64()) else {
                return Ok(true);
            };
            let mut over = true;
            for _ in 0..48 {
                let t = 0.5 * (a.0 + b.0);
                dec.charge_work(curve.work())?;
                let point = curve.evaluate([t, 0.0]).0;
                let uv = surface.project(point, None, dec)?.location.parameters;
                if apart(a.1, uv) {
                    b = (t, uv);
                } else if apart(uv, b.1) {
                    a = (t, uv);
                } else {
                    over = false;
                    break;
                }
            }
            if over {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// How much further than two edges miss each other an axis can be for the corner to be
/// beside its pole. Away from a pole a loose corner misses by far less, and its paths close
/// to what the file is off by.
const BESIDE: f64 = 10.0;

/// Whether two edges of a face meet beside a pole and come to it by different angles. Their
/// corner was meant to be on the pole and misses it by what a file's digits leave out, and
/// each edge by a little else. Then the pole is as much in the face as out of it, and no
/// two paths close there. A reader that is given none finds the corner itself.
fn parts_at_a_pole(
    surface: &crate::tolerant::native::NativeSurface,
    trims: &[&NativeTrim],
    dec: &mut Decider,
) -> Result<bool, Error> {
    let mut loops: BTreeMap<usize, Vec<&NativeTrim>> = BTreeMap::new();
    for trim in trims {
        loops.entry(trim.boundary).or_default().push(trim);
    }
    let place = |uv: [f64; 2], dec: &mut Decider| {
        let location = surface.location(uv)?;
        Ok::<_, Error>(surface.sample(location, dec)?.point_mm)
    };
    for uses in loops.values_mut() {
        uses.sort_by_key(|trim| trim.use_index);
        for (at, trim) in uses.iter().enumerate() {
            let next = uses[(at + 1) % uses.len()];
            let (Some(end), Some(start)) = (trim.samples.last(), next.samples.first()) else {
                continue;
            };
            let (end, start) = (end.surface.parameters, start.surface.parameters);
            for (axis, period) in surface.periods().into_iter().enumerate() {
                let Some(period) = period else { continue };
                let turns = (start[axis] - end[axis]) / period;
                if (turns - turns.round()).abs() <= 1e-4 {
                    continue;
                }
                // Right on the pole the two have an angle of their own.
                let mut across = end;
                across[axis] += 0.5 * period;
                let at = place(end, dec)?;
                let wide = distance(&at, &place(across, dec)?);
                let miss = distance(&at, &place(start, dec)?);
                if wide > 2e-7 && wide < 2.0 * BESIDE * miss {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Whether two latitudes are near enough to be one vertex's.
fn one_latitude(a: f64, b: f64) -> bool {
    (b - a).abs() <= 1e-8 * a.abs().max(1.)
}

/// The latitude at which the traces beside a whole-turn trace meet its vertex:
/// where the next one in its boundary starts, or else where the one before
/// ends. Another whole-turn trace settles nothing, since it is levelled too.
fn met_latitude(face: &[&NativeTrim], trim: &NativeTrim, period: f64) -> Option<f64> {
    let boundary = || {
        face.iter()
            .filter(|other| other.boundary == trim.boundary && other.body == trim.body)
    };
    let count = boundary().map(|other| other.use_index + 1).max()?;
    let beside = |index: usize| {
        let other = boundary().find(|other| other.use_index == index)?;
        let ends =
            [other.samples.first()?, other.samples.last()?].map(|sample| sample.surface.parameters);
        (other.edge != trim.edge && (ends[1][0] - ends[0][0]).abs() < 0.5 * period).then_some(ends)
    };
    let at = trim.use_index;
    beside((at + 1) % count)
        .map(|[first, _]| first[1])
        .or_else(|| beside((at + count - 1) % count).map(|[_, last]| last[1]))
}

/// The latitude both ends of a closed whole-turn trace take: of the two
/// sampled ones, the one nearer `foot`. `None` where they already agree, or
/// lie too far apart to be one vertex's.
fn kept_latitude(first: f64, last: f64, foot: f64) -> Option<f64> {
    if first.to_bits() == last.to_bits() || !one_latitude(first, last) {
        return None;
    }
    Some(if (first - foot).abs() <= (last - foot).abs() {
        first
    } else {
        last
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tolerant::{admission::UvSample, native::NativeLocation};
    use std::f64::consts::TAU;

    #[test]
    fn a_whole_turn_keeps_the_sampled_latitude_nearer_its_foot_point() {
        // ABC 00009392: a closed circle's trace on a cylinder began at
        // v = -0.02214213562375166 and ended at -0.022142135623731546, and the
        // traces meeting its vertex ended at the second.
        let (first, last) = (-0.022_142_135_623_751_66, -0.022_142_135_623_731_546);
        let foot = -0.022_142_135_623_731_5;
        assert_eq!(kept_latitude(first, last, foot), Some(last));
        assert_eq!(kept_latitude(last, first, foot), Some(last));
        assert_eq!(kept_latitude(first, first, foot), None);
        // Ends a millimetre apart are not one vertex's latitude.
        assert_eq!(kept_latitude(1., 1.001, 1.), None);
    }

    /// A trace over `[from, to]`, as one use of `edge`.
    fn trace(edge: &str, use_index: usize, [from, to]: [[f64; 2]; 2]) -> NativeTrim {
        let sample = |parameters| UvSample {
            fraction: 0.,
            curve: NativeLocation {
                chart: 0,
                parameters: [0.; 2],
            },
            surface: NativeLocation {
                chart: 0,
                parameters,
            },
            residual_mm: 0.,
            vertex_residual_mm: None,
            converged: true,
        };
        NativeTrim {
            body: "#1".into(),
            face: "#2".into(),
            boundary: 0,
            use_index,
            edge: edge.into(),
            forward: true,
            source_pcurve: None,
            samples: vec![sample(from), sample(to)],
            reconstructed: false,
            projected: None,
            reparametrised: None,
        }
    }

    #[test]
    fn a_whole_turn_takes_the_latitude_its_neighbours_meet() {
        // ABC 00009392: both ends of a circle's trace on a cylinder lay 5.1e-13
        // from the latitude at which the seam beside it met their vertex.
        let (level, met) = (-0.137_867_965_644_035_73, -0.137_867_965_643_525_7);
        let circle = trace("#3", 0, [[0., level], [TAU, level]]);
        let down = trace("#4", 1, [[TAU, met], [TAU, -1.]]);
        let low = trace("#5", 2, [[TAU, -1.], [0., -1.]]);
        let up = trace("#4", 3, [[0., -1.], [0., met]]);
        let face = [&circle, &down, &low, &up];
        assert_eq!(met_latitude(&face, &circle, TAU), Some(met));
        // The one before it serves where the next goes once round as well.
        let round = trace("#6", 1, [[0., level], [TAU, level]]);
        let face = [&circle, &round, &low, &up];
        assert_eq!(met_latitude(&face, &circle, TAU), Some(met));
        // Alone in its boundary, nothing meets it.
        assert_eq!(met_latitude(&[&circle], &circle, TAU), None);
        assert!(one_latitude(level, met) && !one_latitude(1., 1.001));
    }

    #[test]
    fn a_polygonal_trace_is_cut_on_itself() {
        let points = vec![([0., 1.], 2.), ([4., 1.], 4.), ([6., 3.], 8.)];
        let middle = ([5., 2.], 6.);
        assert_eq!(
            cut_at(&points, 6.),
            Some([vec![points[0], points[1], middle], vec![middle, points[2]]])
        );
        assert_eq!(
            cut_at(&points, 4.),
            Some([points[..2].to_vec(), points[1..].to_vec()])
        );
        assert_eq!(
            [2., 8., 9., 1.].map(|at| cut_at(&points, at)),
            [const { None }; 4]
        );
    }

    #[test]
    fn sampled_knots_start_on_the_readers_branch_of_the_period() {
        // ABC 00008888: reversed arcs ending a hair below a circle's zero
        // angle were sampled from 2π - 3e-13 and 2π - 2.7e-11, one period
        // from the range a STEP reader gives them from their vertices.
        let trace = |start: f64| vec![([0.0; 2], start), ([0.0; 2], start + 0.0335)];
        for start in [TAU - 3.2e-13, TAU - 2.7e-11] {
            let moved = on_reader_branch(trace(start), Some(TAU));
            assert_eq!(
                [moved[0].1, moved[1].1],
                [start - TAU, start + 0.0335 - TAU]
            );
        }
        // Starts the reader keeps; a start below zero; a curve with no period.
        for start in [0.0, 1.0, TAU - 2e-9] {
            assert_eq!(on_reader_branch(trace(start), Some(TAU))[0].1, start);
        }
        assert_eq!(on_reader_branch(trace(-0.5), Some(TAU))[0].1, -0.5 + TAU);
        assert_eq!(
            on_reader_branch(trace(TAU - 3.2e-13), None)[0].1,
            TAU - 3.2e-13
        );
    }
}
