//! Display sampling of admitted native carriers. No exact Model is fabricated.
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

enum EdgeCarrier {
    /// The retained native curve and its end parameters.
    Native(NativeCurve, [f64; 2]),
    Line([P; 2]),
}
impl EdgeCarrier {
    /// What an edge is drawn along: the retained curve, or between the points at
    /// its ends where it is straight.
    fn of_edge(
        import: &TolerantImport,
        edge: &TolerantEdge,
        trim: &NativeTrim,
        ends: [P; 2],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        if edge.degenerate || matches!(edge.curve, Curve::Line(..)) {
            Ok(Self::Line(ends))
        } else {
            Self::of(import, edge, trim, dec)
        }
    }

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
        Ok(Self::Native(
            curve,
            if trim.forward {
                [first, last]
            } else {
                [last, first]
            },
        ))
    }

    fn sample(&self, fraction: f64, dec: &mut Decider) -> Result<P, Refusal> {
        match self {
            Self::Native(curve, range) => {
                // Rounding must not carry the end past the curve.
                let [low, high] = [range[0].min(range[1]), range[0].max(range[1])];
                let parameter = range[0] + fraction * (range[1] - range[0]);
                let parameter = parameter.clamp(low, high);
                curve
                    .sample(curve.location(parameter).map_err(source_error)?, dec)
                    .map(|sample| sample.point_mm)
                    .map_err(source_error)
            }
            Self::Line(ends) => Ok(std::array::from_fn(|axis| {
                ends[0][axis] + fraction * (ends[1][axis] - ends[0][axis])
            })),
        }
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

/// Whether every edge loop of a face runs out along its edges and straight
/// back over the same parameter trace, as a face does whose two edges
/// admission welded into one. Such a face has no area at any sampling. Two
/// uses of one seam edge, a period apart, do not cancel.
fn encloses_nothing(face: &TolerantFace, trims: &FaceTrims<'_>) -> bool {
    let same_trace = |a: &NativeTrim, b: &NativeTrim| {
        a.samples.len() >= 2
            && b.samples.len() >= 2
            && (0..=8).all(|station| {
                let fraction = f64::from(station) / 8.0;
                let [p, q] = [
                    trim_seed(a, fraction, [None; 2]),
                    trim_seed(b, 1.0 - fraction, [None; 2]),
                ];
                (0..2).all(|i| {
                    (p.parameters[i] - q.parameters[i]).abs()
                        <= 1e-9 * (1.0 + p.parameters[i].abs())
                })
            })
    };
    let mut edge_loops = 0;
    for (boundary_index, boundary) in face.loops.iter().enumerate() {
        if boundary.edges.is_empty() {
            continue;
        }
        edge_loops += 1;
        let Some(rows) = trims.get(&(face.name.as_str(), boundary_index)) else {
            return false;
        };
        if rows.len() != boundary.edges.len() {
            return false;
        }
        let cancels = |a: (&TolerantUse, &NativeTrim), b: (&TolerantUse, &NativeTrim)| {
            a.0.edge == b.0.edge && a.0.forward != b.0.forward && same_trace(a.1, b.1)
        };
        let mut open = Vec::new();
        for use_and_trim in boundary.edges.iter().zip(rows.iter().copied()) {
            if open.last().is_some_and(|&last| cancels(last, use_and_trim)) {
                open.pop();
            } else {
                open.push(use_and_trim);
            }
        }
        while open.len() >= 2 && cancels(open[0], *open.last().unwrap()) {
            open.pop();
            open.remove(0);
        }
        if !open.is_empty() {
            return false;
        }
    }
    edge_loops > 0
}

/// Source trims of each face boundary, in use order.
type FaceTrims<'a> = BTreeMap<(&'a str, usize), Vec<&'a NativeTrim>>;

/// Each drawn edge's samples: fraction along the edge and mesh point.
type EdgeRows<'a> = BTreeMap<&'a str, Vec<(f64, usize)>>;

/// A face left out of its body's display because it has no area. A face
/// drawn from its carrier's natural domain is never one.
fn sliver(import: &TolerantImport, body: &str, face: &TolerantFace, trims: &FaceTrims<'_>) -> bool {
    !import
        .evidence()
        .native_domains
        .iter()
        .any(|domain| domain.body == body && domain.face == face.name)
        && encloses_nothing(face, trims)
}

/// The mesh points of the chords of some loops that cross another. One that only
/// touches it is not among them: a point of the one lies on the other, as it does
/// where a hole just reaches the rim, and stays there however fine the chords are.
fn crossing_chords(loops: &[Vec<Node>], dec: &mut Decider) -> Result<Vec<[usize; 2]>, Refusal> {
    let chords = loops.iter().flat_map(|ring| {
        let next = ring.iter().cycle().skip(1);
        ring.iter().zip(next).map(|(a, b)| [*a, *b])
    });
    let found: BTreeSet<[usize; 2]> = crossing(chords, WELD, dec)?
        .into_iter()
        .filter(|(_, crosses)| *crosses)
        .map(|([a, b], _)| [a.mesh.min(b.mesh), a.mesh.max(b.mesh)])
        .collect();
    Ok(found.into_iter().collect())
}

/// Asks for the source curve's own point halfway along every chord of a
/// curved edge that crosses another trim chord, by edge and fraction. A
/// shared edge gains the same samples in every face that uses it.
fn request_splits(
    loops: &[Vec<Node>],
    rows: &EdgeRows<'_>,
    curved: &BTreeSet<&str>,
    requests: &mut BTreeMap<String, Vec<f64>>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let mut chords = BTreeMap::new();
    for (name, row) in rows.iter().filter(|(name, _)| curved.contains(*name)) {
        for pair in row.windows(2) {
            let [a, b] = [pair[0].1, pair[1].1];
            chords
                .entry([a.min(b), a.max(b)])
                .or_insert((*name, (pair[0].0 + pair[1].0) * 0.5));
        }
    }
    for chord in crossing_chords(loops, dec)? {
        if let Some((name, middle)) = chords.get(&chord) {
            requests
                .entry((*name).to_owned())
                .or_default()
                .push(*middle);
        }
    }
    Ok(())
}

/// Notes what a body's display has to do without, unless the caller's limit is
/// the reason.
fn omit(
    omitted: &mut Vec<PreviewOmission<String, String>>,
    omission: PreviewOmission<String, String>,
) -> Result<(), Refusal> {
    if control(omission.reason()) {
        return Err(omission.into_reason());
    }
    omitted.push(omission);
    Ok(())
}

/// Preview one admitted native definition in its source-body coordinates.
/// Assembly placement remains in the source document, not in this body-local
/// preview. The returned triangles have no watertightness or deviation claim.
/// If a retained trim cannot be drawn, returns the usable faces and shared
/// edges, and names each face and edge it left out, with the reason, in
/// [`PreviewMesh::omitted`]. Draw the edges even when `triangles` is
/// empty: some admitted bodies have a visible boundary but no drawable face.
/// This preview never certifies a body.
///
/// A face whose every boundary runs out along its edges and back over the
/// same trace has no area. It is left out of the face set and named there too.
pub fn preview_tolerant_body(
    import: &TolerantImport,
    index: usize,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh<String, String>, Refusal> {
    super::validate(options)?;
    if index >= import.bodies().len() {
        return Err(failure("body index is out of range"));
    }
    let mut preview = preview_body(import, index, options, dec)?;
    let body = import.bodies()[index].definition();
    let (_, trims) = body_trims(import, body.name());
    for face in body.shells().iter().flat_map(|shell| &shell.faces) {
        if sliver(import, body.name(), face, &trims) {
            preview.omitted.push(PreviewOmission::Face {
                face: face.name.clone(),
                reason: Refusal::new(
                    super::WITHOUT_AREA,
                    "its boundary runs out and back along one trace",
                ),
            });
        }
    }
    name_the_missing(body, &mut preview);
    Ok(preview.joined())
}

/// Names every face that has no triangles where the drawing has an open side.
///
/// A face that encloses nothing as it is drawn is passed over, and the faces beside it
/// meet. Where they do not, it is missing, whatever let it through.
fn name_the_missing(body: &TolerantBody, preview: &mut PreviewMesh<String, String>) {
    let mut known: BTreeSet<&str> = preview.faces.iter().map(|face| &*face.face).collect();
    known.extend(
        preview
            .omitted
            .iter()
            .filter_map(|omission| match omission {
                PreviewOmission::Face { face, .. } => Some(&**face),
                PreviewOmission::Edge { .. } => None,
            }),
    );
    let faces = body.shells().iter().flat_map(|shell| &shell.faces);
    let missing: Vec<String> = faces
        .filter(|face| !known.contains(face.name.as_str()))
        .map(|face| face.name.clone())
        .collect();
    if missing.is_empty() {
        return;
    }
    let mut sides: Vec<([usize; 2], i32)> = Vec::with_capacity(preview.triangles.len() * 3);
    for triangle in &preview.triangles {
        let [a, b, c] = triangle.vertices;
        let run = [[a, b], [b, c], [c, a]].into_iter();
        sides.extend(run.map(|[a, b]| ([a.min(b), a.max(b)], if a < b { 1 } else { -1 })));
    }
    sides.sort_unstable();
    let open = sides
        .chunk_by(|a, b| a.0 == b.0)
        .any(|side| side.iter().map(|(_, way)| way).sum::<i32>() != 0);
    if open || preview.triangles.is_empty() {
        let omission = |face| PreviewOmission::Face {
            face,
            reason: failure("the face has no triangles, and the faces beside it do not meet"),
        };
        preview.omitted.extend(missing.into_iter().map(omission));
    }
}

/// Draws the body at the chord target, or where the caller's limits do not
/// reach that far, at the finest of a few coarser targets they do reach. Every
/// pass measures its triangles against its own target, and a face it cannot
/// cover once is left out with the reason.
fn preview_body(
    import: &TolerantImport,
    index: usize,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh<String, String>, Refusal> {
    let mut limit = None;
    for scale in [1, 4, 16, 64] {
        dec.check_deadline()?;
        let coarser = PreviewOptions {
            chord_tolerance: &options.chord_tolerance * &Rational::from(scale),
            ..options.clone()
        };
        let drawn = refund_on_refusal(|| build(import, index, &coarser, dec));
        let mut mesh = match drawn {
            Ok(mesh) => mesh,
            Err(reason) => {
                limit.get_or_insert(reason);
                continue;
            }
        };
        if mesh.triangles.is_empty()
            && !mesh.edges.iter().any(|edge| {
                edge.vertices
                    .windows(2)
                    .any(|pair| distance(mesh.positions[pair[0]], mesh.positions[pair[1]]) > 0.0)
            })
            && let Some(omitted) = mesh.omitted.pop()
        {
            return Err(omitted.into_reason());
        }
        if let Some(reason) = &limit {
            let _ = writeln!(
                std::io::stderr().lock(),
                "native preview drawn at {scale} times the chord target: {}: {}",
                reason.code,
                reason.detail,
            );
        }
        // Of a body that could be either of two solids, the faces are drawn as they are
        // marked.
        let solid = import.bodies()[index].kind() == BodyKind::Solid;
        if solid && import.unsure_side(index).is_none() {
            return looking_out(mesh, &coarser);
        }
        return Ok(mesh);
    }
    dec.check_deadline()?;
    Err(limit.unwrap_or_else(|| failure("body has no drawable target")))
}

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

/// Rounds of chord splitting a pass may spend on its trims.
const SPLIT_ROUNDS: usize = 8;

/// Builds the body's display, without what it cannot draw. It first splits
/// trim chords that cross, and those that bend away from their edge on a
/// face's carrier: each round adds the source curve's own midpoint to every
/// such chord of a shared edge and builds again, until no chord is left or
/// none can be split.
fn build(
    import: &TolerantImport,
    index: usize,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh<String, String>, Refusal> {
    let mut kept = Kept::default();
    let mut round = 0;
    loop {
        let mut requests = BTreeMap::new();
        let splitting = round < SPLIT_ROUNDS;
        let mesh = build_once(
            import,
            index,
            options,
            (&mut kept, splitting.then_some(&mut requests)),
            dec,
        )?;
        let mut added = false;
        let asked = !requests.is_empty();
        for (edge, fractions) in requests {
            let row = kept.refined.entry(edge).or_default();
            for fraction in fractions {
                let at = row.partition_point(|f| *f < fraction);
                if row
                    .get(at)
                    .is_none_or(|f| f.to_bits() != fraction.to_bits())
                {
                    row.insert(at, fraction);
                    added = true;
                }
            }
        }
        if !asked {
            return Ok(mesh);
        }
        // A pass that asks for points leaves the faces undrawn that want them. Where it
        // has them all already, the last pass draws what there is.
        round = if added { round + 1 } else { SPLIT_ROUNDS };
    }
}

/// What one round of splitting leaves to the next. Only the chords split in
/// between ask for new samples.
#[derive(Default)]
struct Kept {
    /// Extra edge samples, by edge.
    refined: BTreeMap<String, Vec<f64>>,
    /// Each edge's samples, by its place in the body.
    rows: BTreeMap<usize, Vec<(f64, P)>>,
    /// Each face's carrier and what closes it, by its place in the body.
    carriers: BTreeMap<usize, (Carrier, Closure)>,
    /// Where an edge's sample lies on a face: by face, boundary, use and
    /// fraction.
    places: BTreeMap<(usize, usize, usize, u64), Uv>,
    /// The trim chords that follow their edge on a face's carrier: by face,
    /// boundary, use and the fractions at their ends.
    straight: BTreeSet<((usize, usize, usize), [u64; 2])>,
}

/// What earlier rounds left, and where a round may ask for more samples.
type Splits<'a> = (&'a mut Kept, Option<&'a mut BTreeMap<String, Vec<f64>>>);

fn build_once(
    import: &TolerantImport,
    index: usize,
    options: &PreviewOptions,
    (kept, mut requests): Splits<'_>,
    dec: &mut Decider,
) -> Result<PreviewMesh<String, String>, Refusal> {
    let body = import.bodies()[index].definition();
    import.compile_carriers(index, dec).map_err(source_error)?;
    let (first_trim, face_trims) = body_trims(import, body.name());
    let mut mesh = PreviewMesh::default();
    let mut omitted = Vec::new();
    let points = body
        .vertices()
        .iter()
        .map(|vertex| point(&vertex.source.point))
        .collect::<Result<Vec<P>, _>>()?;
    let mut places = Places::of(points.iter().copied());
    let vertices = points
        .into_iter()
        .map(|point| places.corner(point, &mut mesh, options))
        .collect::<Result<Vec<_>, _>>()?;
    let mut pieces = vec![1; body.edges().len()];
    for boundary in body
        .shells()
        .iter()
        .flat_map(|shell| &shell.faces)
        .flat_map(|face| &face.loops)
    {
        for usage in &boundary.edges {
            let fewest = fewest_chords(boundary.edges.len());
            pieces[usage.edge] = pieces[usage.edge].max(fewest);
        }
    }
    let mut edges = BTreeMap::new();
    for (index, edge) in body.edges().iter().enumerate() {
        let Some(trim) = first_trim.get(edge.name.as_str()) else {
            continue;
        };
        let ends = edge.vertices.map(|vertex| vertices[vertex]);
        let straight = edge.degenerate || matches!(edge.curve, Curve::Line(..));
        let wanted = kept.refined.get(edge.name.as_str());
        let row = kept.rows.entry(index).or_default();
        let mut sample = |dec: &mut Decider| {
            let missing: Vec<f64> = wanted
                .into_iter()
                .flatten()
                .copied()
                .filter(|fraction| {
                    let at = row.partition_point(|(f, _)| f < fraction);
                    row.get(at)
                        .is_none_or(|(f, _)| f.to_bits() != fraction.to_bits())
                })
                .collect();
            if !row.is_empty() && missing.is_empty() {
                return Ok(());
            }
            let ends = ends.map(|index| mesh.positions[index]);
            let carrier = EdgeCarrier::of_edge(import, edge, trim, ends, dec)?;
            if row.is_empty() {
                let pieces = if straight { 1 } else { pieces[index] };
                *row = edge_samples(&carrier, pieces, options, dec)?;
            }
            // Points of the source curve itself where a chord was split.
            for fraction in missing {
                let at = row.partition_point(|(f, _)| *f < fraction);
                if row
                    .get(at)
                    .is_none_or(|(f, _)| f.to_bits() != fraction.to_bits())
                {
                    row.insert(at, (fraction, carrier.sample(fraction, dec)?));
                }
            }
            Ok(())
        };
        if let Err(reason) = sample(dec) {
            let edge = edge.name.clone();
            omit(&mut omitted, PreviewOmission::Edge { edge, reason })?;
            row.clear();
            continue;
        }
        // The edge ends at its shared vertices, not at the curve's own ends.
        let mut row = row.clone();
        let inner = row.len() - 1;
        row[0] = (0.0, mesh.positions[ends[0]]);
        row[inner] = (1.0, mesh.positions[ends[1]]);
        let target = options.chord_tolerance.to_f64_nearest();
        without_spikes(&mut row, |(_, point)| *point, target);
        let mut samples = vec![(0.0, ends[0])];
        for &(fraction, point) in &row[1..row.len() - 1] {
            samples.push((fraction, push(&mut mesh, point, options)?));
        }
        samples.push((1.0, ends[1]));
        mesh.edges.push(PreviewEdge {
            edge: edge.name.clone(),
            vertices: samples.iter().map(|(_, index)| *index).collect(),
        });
        edges.insert(edge.name.as_str(), samples);
    }
    // Only a curved edge's own points can move its chords; a straight
    // edge's chord is the edge.
    let curved: BTreeSet<&str> = body
        .edges()
        .iter()
        .filter(|edge| requests.is_some() && !edge.degenerate)
        .filter(|edge| !matches!(edge.curve, Curve::Line(..)))
        .map(|edge| edge.name.as_str())
        .collect();
    let mut corners = Corners::new();
    for edge in body.edges().iter().filter(|edge| !edge.degenerate) {
        if let Some(samples) = edges.get(edge.name.as_str()) {
            let row: Vec<usize> = samples.iter().map(|(_, index)| *index).collect();
            note_edge(&mut corners, &row, &mesh.positions, 0.0);
        }
    }
    for (at, vertex) in vertices.iter().zip(body.vertices()) {
        let slack = vertex.tolerance_mm().to_f64_nearest();
        let corner = corners.entry(*at).or_insert(Corner {
            slack,
            long: 0.0,
            apart: slack,
        });
        corner.slack = corner.slack.max(slack);
        corner.apart = corner.apart.max(slack);
    }
    let corner = |at: usize| corners.get(&at).copied();
    let mut sides = Shared::of(&mesh);
    let mut drawn = Vec::new();
    // The boundary of each drawn face whose surface has another part for it.
    let mut regions: BTreeMap<usize, (Region<'_>, usize)> = BTreeMap::new();
    let faces = body.shells().iter().flat_map(|shell| &shell.faces);
    for (face_index, face) in faces.enumerate() {
        if sliver(import, body.name(), face, &face_trims) {
            continue;
        }
        let start = (mesh.positions.len(), mesh.triangles.len(), mesh.faces.len());
        let mut face_mesh = |mesh: &mut PreviewMesh<String, String>, dec: &mut Decider| {
            let collapsed_vertices = face
                .loops
                .iter()
                .flat_map(|boundary| &boundary.edges)
                .map(|usage| &body.edges()[usage.edge])
                .filter(|edge| edge.degenerate)
                .flat_map(|edge| edge.vertices.map(|vertex| vertices[vertex]))
                .collect::<BTreeSet<_>>();
            let surface = face_surface(import, face, dec)?;
            let chord = options.chord_tolerance.to_f64_nearest();
            // What the body records for the face's own edges and vertices.
            let recorded = recorded_tolerance(body, face);
            let natural = import
                .evidence()
                .native_domains
                .iter()
                .find(|domain| domain.body == body.name() && domain.face == face.name);
            let (carrier, closure) = match kept.carriers.entry(face_index) {
                Entry::Occupied(entry) => entry.into_mut(),
                Entry::Vacant(entry) => {
                    let carrier = match surface {
                        Some(source) => Carrier::Native(NativeChart::new(source, recorded, dec)?),
                        None => Carrier::Inferred(SourceChart::new(&face.surface, dec)?),
                    };
                    let near = natural.map(|domain| domain.bounds.map(|[low, _]| low));
                    let near = near.or_else(|| {
                        let mut trims = (0..face.loops.len())
                            .filter_map(|boundary| face_trims.get(&(face.name.as_str(), boundary)));
                        let seed = trims.find_map(|trims| trims.first()?.samples.first());
                        Some(seed?.surface.parameters)
                    });
                    let near = near.unwrap_or_default();
                    let loops = face.loops.iter().map(|own| {
                        let uses = own.edges.iter().filter_map(|usage| {
                            let row = edges.get(body.edges()[usage.edge].name.as_str())?;
                            let points = row.iter().map(|(_, at)| mesh.positions[*at]);
                            Some((usage.edge, travelled(points, usage.forward)))
                        });
                        uses.collect()
                    });
                    let closure = Closure::of(carrier.charts(), recorded, near).with_loops(loops);
                    let turning = Turning {
                        carrier: &carrier,
                        closure: &closure,
                    };
                    for boundary in 0..face.loops.len() {
                        for trim in face_trims
                            .get(&(face.name.as_str(), boundary))
                            .into_iter()
                            .flatten()
                        {
                            let stations = trim.samples.iter();
                            turning
                                .look_past(stations.map(|sample| sample.surface.parameters), dec)?;
                        }
                    }
                    entry.insert((carrier, closure))
                }
            };
            let (carrier, closure) = (&*carrier, &*closure);
            let surface_of_face = Turning { carrier, closure };
            let periods = closure.periods;
            let mut closed_up = false;
            let boundaries = loop {
                let mut boundaries = Vec::new();
                for (boundary_index, boundary) in face.loops.iter().enumerate() {
                    if boundary.edges.is_empty() {
                        continue;
                    }
                    let trim_rows = face_trims
                        .get(&(face.name.as_str(), boundary_index))
                        .ok_or_else(|| failure("native trim evidence is missing"))?;
                    let mut nodes: Vec<Node> = Vec::new();
                    for offset in 0..boundary.edges.len() {
                        let usage_index = if boundary.orientation {
                            offset
                        } else {
                            boundary.edges.len() - 1 - offset
                        };
                        let usage = &boundary.edges[usage_index];
                        let trim = trim_rows[usage_index];
                        let edge = &body.edges()[usage.edge];
                        let row = edges.get(edge.name.as_str()).ok_or_else(|| {
                            failure(format!("shared edge {} has no preview samples", edge.name))
                        })?;
                        // What the body records for this edge and the vertices it
                        // was made to end at, on top of the face's own chord target.
                        let recorded = edge
                            .vertices
                            .iter()
                            .map(|vertex| body.vertices()[*vertex].tolerance_mm())
                            .fold(edge.tolerance_mm(), |most, each| most.max(each))
                            .to_f64_nearest();
                        let reach = options.chord_tolerance.to_f64_nearest() + recorded;
                        // A search that ends further off than the edge is recorded to be
                        // stopped at another place: the far side of a narrow gap, say.
                        let missed = chord.min(recorded * 2.0 + 1e-6);
                        let mut before: Option<(f64, Node)> = None;
                        let mut curve: Option<EdgeCarrier> = None;
                        for offset in 0..row.len() {
                            let (fraction, index) = row[if usage.forward == boundary.orientation {
                                offset
                            } else {
                                row.len() - 1 - offset
                            }];
                            let collapsed = collapsed_vertices.contains(&index);
                            if !collapsed
                                && let Some(node) = nodes.last()
                                && node.mesh == index
                            {
                                before = Some((fraction, *node));
                                continue;
                            }
                            let seed = trim_seed(
                                trim,
                                if usage.forward {
                                    fraction
                                } else {
                                    1.0 - fraction
                                },
                                periods,
                            );
                            let place =
                                (face_index, boundary_index, usage_index, fraction.to_bits());
                            let known = kept.places.get(&place).copied();
                            let mut uv = match (carrier, known) {
                                (_, Some(uv)) => uv,
                                (
                                    Carrier::Native(
                                        chart @ NativeChart {
                                            surface: display, ..
                                        },
                                    ),
                                    None,
                                ) => {
                                    let target = mesh.positions[index];
                                    // The nearest place there is.
                                    let start = chart.start(seed);
                                    let mut projection = display
                                        .project(target, Some(start), dec)
                                        .map_err(source_error)?;
                                    // A corner may lie beside a pole, or another
                                    // point where the search did not get there.
                                    // Between corners, a chord that turns far asks
                                    // for the poles below.
                                    let asks = projection.residual_mm > missed
                                        || surface_of_face.known_pole()
                                        || corners.contains_key(&index)
                                            && surface_of_face
                                                .narrow(projection.location.parameters, dec)?;
                                    if asks
                                        && let Some((uv, off)) = surface_of_face.beside_pole(
                                            target,
                                            (&nodes, start.parameters),
                                            dec,
                                        )?
                                        && off <= chord
                                        && let Ok(place) = display.location(chart.wrap(uv))
                                    {
                                        // The search would stop short of its digits.
                                        projection.location = place;
                                        projection.residual_mm = off;
                                    }
                                    // Where it is far off, the evidence's own turn may
                                    // be another than the node's before this one.
                                    if projection.residual_mm > missed {
                                        let near =
                                            nodes.last().map_or(seed.parameters, |node| node.uv);
                                        projection.location.parameters = display.align_parameters(
                                            projection.location.parameters,
                                            Some(near),
                                        );
                                    }
                                    // The face's triangles are measured on its carrier,
                                    // so a boundary sample's own miss is checked here,
                                    // once, against what the body admits for it.
                                    if projection.residual_mm > reach {
                                        return Err(failure(format!(
                                            "a sample of edge {} is {:e} mm from face {}, past the {recorded:e} mm recorded for the edge",
                                            edge.name, projection.residual_mm, face.name
                                        )));
                                    }
                                    projection.location.parameters
                                }
                                _ => seed.parameters,
                            };
                            uv = surface_of_face.same_side(uv, &nodes, dec)?;
                            kept.places.insert(place, uv);
                            // The record has so few samples along a thread that they
                            // can skip a turn. A trim runs on without a jump from
                            // one node to the next, but at a pole, whose own turn
                            // the drawing finds.
                            if let Some(previous) = nodes.last() {
                                for (axis, period) in periods.iter().enumerate() {
                                    if let Some(period) = *period {
                                        let expected = previous.uv[axis];
                                        uv[axis] +=
                                            ((expected - uv[axis]) / period).round() * period;
                                    }
                                }
                            }
                            if nodes.last().is_some_and(|node| {
                                node.mesh == index
                                    && (node.uv[0] - uv[0]).hypot(node.uv[1] - uv[1]) <= 1e-8
                            }) {
                                continue;
                            }
                            // A chord straight in space can bend on the carrier: the
                            // face would then end off its edge, and triangles pile
                            // up between the two. Both faces take the split.
                            if let (false, Some(requests), Some((start, from))) =
                                (edge.degenerate, requests.as_deref_mut(), before)
                            {
                                let at_use = (face_index, boundary_index, usage_index);
                                let span = (at_use, [start, fraction].map(f64::to_bits));
                                // Later rounds ask only about the chords they split.
                                if !kept.straight.contains(&span) {
                                    let ends = [from.mesh, index];
                                    let piece = Chord {
                                        uv: [from.uv, uv],
                                        points: ends.map(|at| mesh.positions[at]),
                                        corners: ends.map(corner),
                                        range: [start, fraction],
                                    };
                                    let mut along = |at: f64, dec: &mut Decider| {
                                        let curve = match &mut curve {
                                            Some(curve) => curve,
                                            empty => {
                                                let ends = edge
                                                    .vertices
                                                    .map(|end| mesh.positions[vertices[end]]);
                                                let trim = first_trim[edge.name.as_str()];
                                                empty.insert(EdgeCarrier::of_edge(
                                                    import, edge, trim, ends, dec,
                                                )?)
                                            }
                                        };
                                        curve.sample(at, dec)
                                    };
                                    let mut places =
                                        surface_of_face.round_poles(&piece, &mut along, dec)?;
                                    if places.is_empty() {
                                        let mut place = |at: f64, near: Uv, dec: &mut Decider| {
                                            let Carrier::Native(display) = carrier else {
                                                let own = if usage.forward { at } else { 1.0 - at };
                                                let seed = trim_seed(trim, own, periods);
                                                return Ok(Some(seed.parameters));
                                            };
                                            let point = along(at, dec)?;
                                            let found =
                                                optional(display.project(point, Some(near), dec))?;
                                            let found = found.filter(|(_, off)| *off <= reach);
                                            Ok(found.map(|(uv, _)| uv))
                                        };
                                        places = straightened(
                                            &surface_of_face,
                                            &piece,
                                            chord,
                                            &mut place,
                                            dec,
                                        )?;
                                    } else {
                                        // The face was read before its pole was
                                        // known.
                                        kept.places.retain(|place, _| place.0 != face_index);
                                    }
                                    if places.is_empty() {
                                        kept.straight.insert(span);
                                    } else {
                                        requests
                                            .entry(edge.name.clone())
                                            .or_default()
                                            .extend(places);
                                    }
                                }
                            }
                            let node = Node { uv, mesh: index };
                            before = Some((fraction, node));
                            nodes.push(node);
                        }
                    }
                    // Out along one chord and back: as drawn it encloses nothing,
                    // and the faces beside it meet in that chord.
                    if nodes.len() == 3 && nodes[0].mesh == nodes[2].mesh {
                        closed_up = true;
                        continue;
                    }
                    if nodes.len() < 4 || nodes[0].mesh != nodes.last().unwrap().mesh {
                        return Err(failure("native trim loop is not closed"));
                    }
                    let first = nodes[0];
                    let last = *nodes.last().unwrap();
                    let first_usage = &boundary.edges[if boundary.orientation {
                        0
                    } else {
                        boundary.edges.len() - 1
                    }];
                    let vertex = body.edges()[first_usage.edge].vertices
                        [usize::from(first_usage.forward != boundary.orientation)];
                    let tolerance = body.vertices()[vertex].tolerance_mm().to_f64_nearest();
                    for endpoint in [first, last] {
                        if distance(
                            carrier.position(endpoint.uv, dec)?,
                            mesh.positions[first.mesh],
                        ) > tolerance
                        {
                            return Err(failure(
                                "native UV closure exceeds its measured vertex tolerance",
                            ));
                        }
                    }
                    boundaries.push(nodes);
                }
                if !surface_of_face.look_back(&boundaries, &corners, dec)? {
                    break boundaries;
                }
                // Placed beside poles that nobody knew of.
                kept.places.retain(|place, _| place.0 != face_index);
                kept.straight.retain(|(at_use, _)| at_use.0 != face_index);
            };
            if closed_up && boundaries.is_empty() {
                return Ok(None);
            }
            // Every face is built again with the splits asked for so far.
            if requests.as_ref().is_some_and(|asked| !asked.is_empty()) {
                return Ok(None);
            }
            let mut poles = face.loops.iter().filter_map(|boundary| boundary.vertex);
            let vertex = poles.next().filter(|_| poles.next().is_none()).map(|i| {
                (
                    vertices[i],
                    body.vertices()[i].tolerance_mm().to_f64_nearest(),
                )
            });
            let region = Region {
                name: &face.name,
                // Against the surface's u and v, which its boundaries are in.
                same_sense: face.same_sense != carrier.faces_back(),
                boundaries,
                vertex,
                natural: natural.map(|domain| domain.bounds),
                closure: closure.clone(),
                corners: &corners,
            };
            let found = draw(
                &region,
                carrier,
                (false, &mut sides),
                |loops, dec| {
                    let Some(requests) = requests.as_deref_mut() else {
                        return Ok(false);
                    };
                    request_splits(loops, &edges, &curved, requests, dec)?;
                    Ok(!requests.is_empty())
                },
                mesh,
                options,
                dec,
            )?;
            Ok(found.map(|found| (found, region)))
        };
        match face_mesh(&mut mesh, dec) {
            Ok(None) => {}
            Ok(Some((face, region))) => {
                if face.choice {
                    regions.insert(drawn.len(), (region, face_index));
                }
                drawn.push(face);
            }
            Err(reason) => {
                let face = face.name.clone();
                omit(&mut omitted, PreviewOmission::Face { face, reason })?;
                mesh.positions.truncate(start.0);
                mesh.triangles.truncate(start.1);
                mesh.faces.truncate(start.2);
            }
        }
    }
    // A pass that asked for finer edges is not the one shown.
    if requests.is_none_or(|asked| asked.is_empty()) {
        let carriers = &kept.carriers;
        let mut other = |face: usize, mesh: &mut PreviewMesh<String, String>, dec: &mut Decider| {
            let (region, at) = &regions[&face];
            draw_other(region, &carriers[at].0, &mut sides, mesh, options, dec)
        };
        let solid = 0..drawn.len();
        settle(&mut mesh, &drawn, &[solid], &mut other, dec)?;
    }
    mesh.omitted = omitted;
    dec.check_deadline()?;
    Ok(mesh)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two straight degree-one splines between the same two vertices, 1.5 um
    /// apart, which admission welds into one edge.
    const WELDED_DIGON: &str = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('welded digon'),'2;1');
FILE_NAME('digon.step','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',(1.,2.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=PLANE('',#4);
#6=CARTESIAN_POINT('',(1.,2.,0.));
#7=CARTESIAN_POINT('',(1.2,2.01,0.));
#8=VERTEX_POINT('',#6);
#9=VERTEX_POINT('',#7);
#10=B_SPLINE_CURVE_WITH_KNOTS('',1,(#6,#7),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);
#11=CARTESIAN_POINT('',(1.2,2.0115,0.));
#12=CARTESIAN_POINT('',(1.,2.0015,0.));
#13=B_SPLINE_CURVE_WITH_KNOTS('',1,(#11,#12),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);
#14=EDGE_CURVE('',#8,#9,#10,.T.);
#15=EDGE_CURVE('',#9,#8,#13,.T.);
#16=ORIENTED_EDGE('',*,*,#14,.T.);
#17=ORIENTED_EDGE('',*,*,#15,.T.);
#18=EDGE_LOOP('',(#16,#17));
#19=FACE_BOUND('',#18,.T.);
#20=FACE_SURFACE('',(#19),#5,.T.);
#21=CLOSED_SHELL('',(#20));
#22=SHELL_BASED_SURFACE_MODEL('',(#21));
#23=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );
#24=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#23)) REPRESENTATION_CONTEXT('','') );
#25=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#22),#24);
ENDSEC;
END-ISO-10303-21;";

    #[test]
    fn a_welded_digon_is_left_out_rather_than_refused() {
        let source = WELDED_DIGON.as_bytes();
        let import = catallax_import::tolerant::admission::import_step(
            source,
            &catallax_import::sha256_hex(source),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
        let body = import.bodies()[0].definition();
        let (_, trims) = body_trims(&import, body.name());
        let [face] = body.shells()[0].faces.as_slice() else {
            panic!("one face");
        };
        let [boundary] = face.loops.as_slice() else {
            panic!("one boundary");
        };
        // Admission made the two source edges one, used out and back.
        assert_eq!(boundary.edges.len(), 2);
        assert_eq!(boundary.edges[0].edge, boundary.edges[1].edge);
        assert!(sliver(&import, body.name(), face, &trims));
        // The first pass draws the body: its edge and no face.
        let mesh = build(
            &import,
            0,
            &PreviewOptions::default(),
            &mut Decider::default(),
        )
        .unwrap();
        assert!(mesh.omitted.is_empty());
        assert!(mesh.faces.is_empty() && mesh.triangles.is_empty());
        assert_eq!(mesh.edges.len(), 1);
    }

    /// Two lines on a cylinder between the same two vertices, 0.06 um apart, as a
    /// public file has them. Each is one chord, so the face encloses nothing as it is
    /// drawn, and the faces beside it meet there.
    #[test]
    fn a_face_between_two_equal_chords_is_passed_over() {
        let data = "#1=CARTESIAN_POINT('',(29.0630249607978,10.795,-13.5523111083699));
#2=DIRECTION('',(0.,-1.,0.));
#3=DIRECTION('',(0.979628198366334,0.,0.200819802224608));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=CYLINDRICAL_SURFACE('',#4,25.4);
#6=CARTESIAN_POINT('',(49.2682708548393,15.5575,1.83950614500094));
#7=CARTESIAN_POINT('',(49.2682708548393,6.0325,1.83950614500092));
#8=VERTEX_POINT('',#6);
#9=VERTEX_POINT('',#7);
#10=CARTESIAN_POINT('',(49.2683077166824,10.795,1.83945775536862));
#11=CARTESIAN_POINT('',(49.268269339899,10.795,1.83950813370798));
#12=VECTOR('',#2,1.);
#13=LINE('',#10,#12);
#26=LINE('',#11,#12);
#14=EDGE_CURVE('',#8,#9,#13,.T.);
#15=EDGE_CURVE('',#8,#9,#26,.T.);
#16=ORIENTED_EDGE('',*,*,#14,.F.);
#17=ORIENTED_EDGE('',*,*,#15,.T.);
#27=ORIENTED_EDGE('',*,*,#15,.F.);
#28=ORIENTED_EDGE('',*,*,#14,.T.);
#29=EDGE_LOOP('',(#27,#28));
#30=FACE_BOUND('',#29,.T.);
#31=FACE_SURFACE('',(#30),#5,.F.);
";
        let [from, to] = ["#1=CART", "#18=EDGE"].map(|at| WELDED_DIGON.find(at).unwrap());
        // The second face runs the two edges the other way: a free edge would be joined
        // to the one beside it.
        let rest = WELDED_DIGON[to..].replace("(#20)", "(#20,#31)");
        let source = [&WELDED_DIGON[..from], data, &rest].concat();
        let source = source.as_bytes();
        let import = catallax_import::tolerant::admission::import_step(
            source,
            &catallax_import::sha256_hex(source),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
        let body = import.bodies()[0].definition();
        let (_, trims) = body_trims(&import, body.name());
        assert_eq!(body.shells()[0].faces.len(), 2);
        for face in &body.shells()[0].faces {
            // Admission leaves them two, each with a trace of its own.
            let edges = &face.loops[0].edges;
            assert_ne!(edges[0].edge, edges[1].edge);
            assert!(!sliver(&import, body.name(), face, &trims));
        }
        let options = PreviewOptions::default();
        let mesh = build(&import, 0, &options, &mut Decider::default()).unwrap();
        assert!(mesh.omitted.is_empty(), "{:?}", mesh.omitted);
        assert!(mesh.faces.is_empty() && mesh.triangles.is_empty());
        assert_eq!(mesh.edges.len(), 2);
    }
}
