//! What the skin of an opened body reads of the file's own curves and surfaces.
//!
//! The carriers are sampled in binary64: the preview takes thousands of samples
//! per face and claims no bound on any of them, and an enclosing evaluation of
//! each costs a body's whole allowance.
use std::{
    collections::{BTreeMap, BTreeSet, btree_map::Entry},
    io::Write,
};

use catallax_import::{
    Curve,
    geometry_source::Topology,
    tolerant::{
        TolerantBody, TolerantEdge, TolerantFace, TolerantUse,
        admission::{NativeTrim, TolerantImport},
        native::{NativeCurve, NativeLocation, NativeSurface},
    },
};
use catallax_numbers::{Decider, Rational, Refusal, refund_on_refusal};
use catallax_topology::BodyKind;

use super::{
    PreviewOmission,
    body::preview_body,
    imported::{Node, SourceChart, SurfaceSamples, off_chord, push, without_spikes},
    looking_out,
    places::Places,
    region::{
        Limits, OUT_OF_STEP, Region, TURN_DEPTH, WELD, control, crossing, distance, draw,
        draw_other, failure, fewest_chords, follows, optional, straightened, turns_far,
    },
    shell::settle,
    sides::Shared,
    turning::{Chord, Closure, Corner, Corners, Turning, closes, note_edge, travelled},
};
use crate::{PreviewEdge, PreviewMesh, PreviewOptions};

mod skin;
pub use skin::TolerantSkin;

type P = [f64; 3];
type Uv = [f64; 2];
fn source_error(error: catallax_import::tolerant::Error) -> Refusal {
    match error {
        catallax_import::tolerant::Error::Numerical(error) => error,
        other => failure(format!("{other:?}")),
    }
}
fn point(value: &[Rational; 3]) -> Result<P, Refusal> {
    let point = value.each_ref().map(Rational::to_f64_nearest);
    if point.iter().all(|coordinate| coordinate.is_finite()) {
        Ok(point)
    } else {
        Err(failure("vertex exceeds binary64 range"))
    }
}

/// A retained native surface with what closes its chart.
pub(super) struct NativeChart {
    surface: NativeSurface,
    /// For each parameter axis along which the surface closes on itself,
    /// whether it declares a period or not, where a turn starts and its width.
    seams: Limits,
    /// The finite limits of its charts.
    pub limits: Limits,
    /// Whether the surface's normal is against that of its u and v.
    pub faces_back: bool,
}
impl NativeChart {
    /// Makes a surface for the display of a face whose edges and vertices the
    /// body records to a tolerance.
    pub(super) fn new(
        source: &NativeSurface,
        tolerance: f64,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let limits = source
            .limits()
            .map(|range| range.filter(|[low, high]| low < high));
        let mut chart = Self {
            surface: source.clone(),
            seams: [None; 2],
            limits,
            faces_back: source.faces_back(),
        };
        let mut seams = [None; 2];
        for (axis, seam) in seams.iter_mut().enumerate() {
            *seam = match (source.periods()[axis], limits[axis]) {
                (Some(period), range) => Some([range.map_or(0.0, |[low, _]| low), period]),
                (None, Some([low, high])) if closes(&chart, (axis, limits), tolerance, dec)? => {
                    Some([low, high - low])
                }
                _ => None,
            };
        }
        chart.seams = seams;
        Ok(chart)
    }
    pub(super) fn periods(&self) -> [Option<f64>; 2] {
        self.seams.map(|seam| seam.map(|[_, width]| width))
    }
    /// A parameter past either end of a closed axis is read one turn back, and
    /// one past an open end by rounding alone at that end. Parameters inside the
    /// axis are left exactly as they are.
    fn wrap(&self, mut uv: Uv) -> Uv {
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
    /// A trim's place as a search can start from it. A trim runs on past the seam
    /// of a surface that closes without saying so, and the surface does not.
    fn start(&self, place: NativeLocation) -> NativeLocation {
        let wrapped = self.wrap(place.parameters);
        if wrapped.map(f64::to_bits) == place.parameters.map(f64::to_bits) {
            return place;
        }
        self.surface.location(wrapped).unwrap_or(place)
    }
    /// The parameters of a point of the surface, and how far off it is.
    pub(super) fn project(
        &self,
        point: P,
        near: Option<Uv>,
        dec: &mut Decider,
    ) -> Result<(Uv, f64), Refusal> {
        let seed = near.and_then(|uv| self.surface.location(self.wrap(uv)).ok());
        let found = self
            .surface
            .project(point, seed, dec)
            .map_err(source_error)?;
        Ok((found.location.parameters, found.residual_mm))
    }
}
impl SurfaceSamples for NativeChart {
    fn position(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        let location = self.surface.location(self.wrap(uv)).map_err(source_error)?;
        self.surface
            .sample(location, dec)
            .map(|sample| sample.point_mm)
            .map_err(source_error)
    }
    fn normal(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        let location = self.surface.location(self.wrap(uv)).map_err(source_error)?;
        self.surface
            .sampled_normal(location, dec)
            .map_err(source_error)?
            .ok_or_else(|| failure("native sampled normal collapsed"))
    }
    fn corners(&self, axis: usize) -> Vec<f64> {
        self.surface.corners(axis)
    }
}

/// A face's surface: retained as the file has it, or made from what it says.
enum Carrier {
    Native(NativeChart),
    Inferred(SourceChart),
}
impl Carrier {
    fn charts(&self) -> ([Option<f64>; 2], Limits) {
        match self {
            Self::Native(chart) => (chart.periods(), chart.limits),
            Self::Inferred(chart) => (chart.periods(), chart.limits()),
        }
    }
    fn faces_back(&self) -> bool {
        match self {
            Self::Native(chart) => chart.faces_back,
            Self::Inferred(chart) => chart.faces_back(),
        }
    }
}
impl SurfaceSamples for Carrier {
    fn position(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        match self {
            Self::Native(chart) => chart.position(uv, dec),
            Self::Inferred(chart) => SurfaceSamples::position(chart, uv, dec),
        }
    }
    fn normal(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        match self {
            Self::Native(chart) => chart.normal(uv, dec),
            Self::Inferred(chart) => SurfaceSamples::normal(chart, uv, dec),
        }
    }
    fn corners(&self, axis: usize) -> Vec<f64> {
        match self {
            Self::Native(chart) => chart.corners(axis),
            Self::Inferred(chart) => chart.corners(axis),
        }
    }
}

/// The retained native curve of an edge and its end parameters.
struct EdgeCarrier(NativeCurve, [f64; 2]);
impl EdgeCarrier {
    /// The curve of an edge that is not straight: what was drawn for it, or the retained one.
    fn of(
        import: &TolerantImport,
        edge: &TolerantEdge,
        trim: &NativeTrim,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let curve = match NativeCurve::drawn(edge) {
            Some(curve) => curve,
            None => match topology(import, &edge.name, dec)? {
                Some(Topology::Edge {
                    curve: Some(curve), ..
                }) => import.native_curve(curve),
                _ => None,
            }
            .cloned()
            .ok_or_else(|| failure("active edge has no retained native carrier"))?,
        };
        let first = trim.samples.first().unwrap().curve.parameters[0];
        let last = trim.samples.last().unwrap().curve.parameters[0];
        Ok(Self(
            curve,
            if trim.forward {
                [first, last]
            } else {
                [last, first]
            },
        ))
    }

    fn sample(&self, fraction: f64, dec: &mut Decider) -> Result<P, Refusal> {
        let Self(curve, range) = self;
        // Rounding must not carry the end past the curve.
        let [low, high] = [range[0].min(range[1]), range[0].max(range[1])];
        let parameter = range[0] + fraction * (range[1] - range[0]);
        let parameter = parameter.clamp(low, high);
        curve
            .sample(curve.location(parameter).map_err(source_error)?, dec)
            .map(|sample| sample.point_mm)
            .map_err(source_error)
    }
}

/// What the source file says of an edge or face, by its name in the body.
fn topology(
    import: &TolerantImport,
    name: &str,
    dec: &mut Decider,
) -> Result<Option<Topology>, Refusal> {
    name.strip_prefix('#')
        .and_then(|name| name.parse().ok())
        .map(|entity| import.parsed_source().topology(entity, dec))
        .transpose()
        .map_err(|error| failure(format!("{error:?}")))
}

/// A face's surface as the file has it, if the body still uses that.
fn face_surface<'a>(
    import: &'a TolerantImport,
    face: &TolerantFace,
    dec: &mut Decider,
) -> Result<Option<&'a NativeSurface>, Refusal> {
    Ok(match topology(import, &face.name, dec)? {
        Some(Topology::Face {
            surface: Some(surface),
            ..
        }) => import.native_surface(surface),
        _ => None,
    })
}

/// The most the body records for a face's own edges and vertices.
fn recorded_tolerance(body: &TolerantBody, face: &TolerantFace) -> f64 {
    face.loops
        .iter()
        .flat_map(|boundary| &boundary.edges)
        .map(|usage| &body.edges()[usage.edge])
        .flat_map(|edge| {
            let ends = edge
                .vertices
                .map(|vertex| body.vertices()[vertex].tolerance_mm());
            ends.into_iter().chain([edge.tolerance_mm()])
        })
        .map(Rational::to_f64_nearest)
        .fold(0.0, f64::max)
}

/// Samples an edge until its chords follow the curve within an eighth of the
/// chord target, at `pieces` chords or more, each sample by its fraction along
/// the edge. A straight-walled face takes no other points, so its edges alone
/// say how closely it is drawn.
/// The miss is measured between the curve's own points. An edge's end
/// vertices may lie off the curve by the tolerance recorded for them, which
/// no subdivision removes and which says nothing about the chords between.
fn edge_samples(
    carrier: &EdgeCarrier,
    pieces: u32,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<(f64, P)>, Refusal> {
    let target = options.chord_tolerance.to_f64_nearest() * 0.125;
    let points = [
        carrier.sample(0.0, dec)?,
        carrier.sample(0.5, dec)?,
        carrier.sample(1.0, dec)?,
    ];
    let mut output = vec![(0.0, points[0])];
    let mut stack = vec![(0.0, 1.0, points, 0)];
    while let Some((a, b, [first, actual, last], depth)) = stack.pop() {
        dec.charge_work(1)?;
        let mid = (a + b) * 0.5;
        let quarters = [
            carrier.sample((a + mid) * 0.5, dec)?,
            carrier.sample((mid + b) * 0.5, dec)?,
        ];
        let ends = [first, last];
        let coarse = depth < TURN_DEPTH && turns_far(ends, actual, quarters);
        let mut fine = 1 << depth >= pieces && !coarse && follows(ends, actual, quarters, target);
        if fine {
            let between = carrier.sample(a + (b - a) * OUT_OF_STEP, dec)?;
            fine = off_chord(between, ends) <= target;
        }
        if fine {
            if output.len() > options.max_vertices {
                return Err(Refusal::new(
                    "mesh.preview-resource-limit",
                    "import preview reached max_vertices",
                ));
            }
            output.push((b, last));
        } else {
            if depth == 24 || mid <= a || mid >= b {
                return Err(failure("edge subdivision reached its sampling limit"));
            }
            stack.push((mid, b, [actual, quarters[1], last], depth + 1));
            stack.push((a, mid, [first, quarters[0], actual], depth + 1));
        }
    }
    Ok(output)
}

/// Where the evidence puts a trim at a fraction of its edge. Two stations a trim
/// has on either side of a seam are taken the short way, over it.
fn trim_seed(trim: &NativeTrim, fraction: f64, periods: [Option<f64>; 2]) -> NativeLocation {
    let next = trim
        .samples
        .partition_point(|sample| sample.fraction < fraction)
        .min(trim.samples.len() - 1)
        .max(1);
    let first = next - 1;
    let width = trim.samples[next].fraction - trim.samples[first].fraction;
    let weight = ((fraction - trim.samples[first].fraction) / width).clamp(0.0, 1.0);
    let a = trim.samples[first].surface;
    let b = trim.samples[next].surface;
    NativeLocation {
        chart: a.chart,
        parameters: std::array::from_fn(|axis| {
            let mut step = b.parameters[axis] - a.parameters[axis];
            if let Some(period) = periods[axis] {
                step -= (step / period).round() * period;
            }
            a.parameters[axis] + weight * step
        }),
    }
}

/// Source trims of each face boundary, in use order.
type FaceTrims<'a> = BTreeMap<(&'a str, usize), Vec<&'a NativeTrim>>;

/// A body's source trims: the first for each edge, and each face boundary's
/// in use order.
fn body_trims<'a>(
    import: &'a TolerantImport,
    body: &str,
) -> (BTreeMap<&'a str, &'a NativeTrim>, FaceTrims<'a>) {
    let mut first_trim = BTreeMap::new();
    let mut face_trims = FaceTrims::new();
    for trim in import
        .evidence()
        .native_trims
        .iter()
        .filter(|trim| trim.body == body)
    {
        first_trim.entry(trim.edge.as_str()).or_insert(trim);
        face_trims
            .entry((&trim.face, trim.boundary))
            .or_default()
            .push(trim);
    }
    for trims in face_trims.values_mut() {
        trims.sort_by_key(|trim| trim.use_index);
    }
    (first_trim, face_trims)
}
