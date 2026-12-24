//! Display sampling of admitted native carriers. No exact Model is fabricated.
//!
//! The carriers are sampled in binary64 through their display variants: the
//! preview takes thousands of samples per face and claims no bound on any of
//! them, and an enclosing evaluation of each costs a body's whole allowance.
use std::{
    collections::{BTreeMap, BTreeSet, btree_map::Entry},
    io::Write,
};

use catallax_import::{
    Curve,
    geometry_source::Topology,
    tolerant::{
        TolerantFace, TolerantUse,
        admission::{NativeTrim, TolerantImport},
        native::{DisplayCurve, DisplaySurface, NativeLocation, NativeSurface},
    },
};
use catallax_numbers::{Decider, Rational, Refusal, refund_on_refusal};

use super::{
    imported::{Node, SourceChart, SurfaceSamples, push},
    region::{
        Limits, Region, bends, control, distance, draw, face_alike, failure, follows, misread,
        optional,
    },
};
use crate::{PreviewEdge, PreviewMesh, PreviewOptions};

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

/// For each parameter axis along which a native spline closes on itself
/// without declaring a period, the axis's lower limit and its width.
type Seams = Limits;

enum Carrier {
    /// The retained native surface, made for display, and its seams.
    Native(Box<DisplaySurface>, Seams),
    Inferred(SourceChart),
}
impl Carrier {
    /// A parameter past either end of a closed axis is read one turn back.
    /// Parameters inside the axis are left exactly as they are.
    fn wrap(&self, mut uv: Uv) -> Uv {
        if let Self::Native(_, seams) = self {
            for (value, seam) in uv.iter_mut().zip(seams) {
                if let Some([low, width]) = *seam
                    && !(low..=low + width).contains(value)
                {
                    *value = low + (*value - low).rem_euclid(width);
                }
            }
        }
        uv
    }
}
impl SurfaceSamples for Carrier {
    fn position(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        match self {
            Self::Native(surface, _) => surface
                .sample(surface.location(self.wrap(uv)).map_err(source_error)?, dec)
                .map(|sample| sample.point_mm)
                .map_err(source_error),
            Self::Inferred(surface) => SurfaceSamples::position(surface, uv, dec),
        }
    }
    fn normal(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        let Self::Native(surface, _) = self else {
            let Self::Inferred(surface) = self else {
                unreachable!()
            };
            return SurfaceSamples::normal(surface, uv, dec);
        };
        let location = surface.location(self.wrap(uv)).map_err(source_error)?;
        surface
            .sampled_normal(location, dec)
            .map_err(source_error)?
            .ok_or_else(|| failure("native sampled normal collapsed"))
    }
}

enum EdgeCarrier {
    /// The retained native curve, made for display, and its end parameters.
    Native(Box<DisplayCurve>, [f64; 2]),
    Line([P; 2]),
}
impl EdgeCarrier {
    fn sample(&self, fraction: f64, dec: &mut Decider) -> Result<P, Refusal> {
        match self {
            Self::Native(curve, range) => {
                let parameter = range[0] + fraction * (range[1] - range[0]);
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
        if 1 << depth >= pieces && follows([first, last], actual, quarters, target) {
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

/// The place nearest a point among a grid of a surface's own points, where its
/// chart is bounded or turns: a start for a search that others led astray.
fn nearest_place(
    source: &NativeSurface,
    surface: &DisplaySurface,
    target: P,
    dec: &mut Decider,
) -> Result<Option<NativeLocation>, Refusal> {
    const STEPS: u32 = 24;
    // An axis with neither is a line's length, or an angle the chart does not
    // say it turns by, as a trimmed circle's is: one turn holds all of those.
    let [u, v] = [0, 1].map(|axis| {
        let turn = source.periods()[axis].unwrap_or(source.angular_period());
        limits(source, axis).unwrap_or([0.0, turn])
    });
    let mut best: Option<(f64, NativeLocation)> = None;
    for i in 0..=STEPS {
        for j in 0..=STEPS {
            let at = |[low, high]: [f64; 2], step: u32| {
                low + (high - low) * f64::from(step) / f64::from(STEPS)
            };
            let Ok(location) = surface.location([at(u, i), at(v, j)]) else {
                continue;
            };
            let sample = optional(surface.sample(location, dec).map_err(source_error))?;
            if let Some(sample) = sample {
                let away = distance(sample.point_mm, target);
                if best.is_none_or(|(least, _)| away < least) {
                    best = Some((away, location));
                }
            }
        }
    }
    Ok(best.map(|(_, location)| location))
}

fn trim_seed(trim: &NativeTrim, fraction: f64) -> NativeLocation {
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
            a.parameters[axis] + weight * (b.parameters[axis] - a.parameters[axis])
        }),
    }
}

/// The finite limits of a native surface's charts along one axis.
fn limits(source: &NativeSurface, axis: usize) -> Option<[f64; 2]> {
    let mut range: Option<[f64; 2]> = None;
    for chart in 0..source.chart_count() {
        let [Some(low), Some(high)] = &source.domain(chart)[axis] else {
            return None;
        };
        let [low, high] = [low, high].map(catallax_numbers::Rational::to_f64_nearest);
        range = Some(range.map_or([low, high], |[a, b]| [a.min(low), b.max(high)]));
    }
    range.filter(|[low, high]| low < high)
}

/// The axes along which a native carrier with no declared period closes on
/// itself, as a spline whose first and last control rows coincide does. Its
/// first and last parameter lines must be one curve: nine samples along
/// them agree within `target`. Trims on such a carrier cross the seam
/// between those lines, and are read on one turn of the closed axis.
fn seams(
    source: &NativeSurface,
    carrier: &Carrier,
    target: f64,
    dec: &mut Decider,
) -> Result<Seams, Refusal> {
    let mut seams = [None; 2];
    for (axis, seam) in seams.iter_mut().enumerate() {
        if source.periods()[axis].is_some() {
            continue;
        }
        let (Some([low, high]), Some([from, to])) =
            (limits(source, axis), limits(source, 1 - axis))
        else {
            continue;
        };
        let mut closed = true;
        for station in 0..=8 {
            let mut start = [0.0; 2];
            start[1 - axis] = from + (to - from) * f64::from(station) / 8.0;
            start[axis] = low;
            let mut end = start;
            end[axis] = high;
            let (Some(start), Some(end)) = (
                optional(carrier.position(start, dec))?,
                optional(carrier.position(end, dec))?,
            ) else {
                closed = false;
                break;
            };
            let gap = distance(start, end);
            if gap.is_nan() || gap > target {
                closed = false;
                break;
            }
        }
        if closed {
            *seam = Some([low, high - low]);
        }
    }
    Ok(seams)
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
                let [p, q] = [trim_seed(a, fraction), trim_seed(b, 1.0 - fraction)];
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

/// The trim chords, as the mesh indices at their ends, that cross or touch
/// another trim chord in the parameter plane.
fn crossing_chords(loops: &[Vec<Node>], dec: &mut Decider) -> Result<Vec<[usize; 2]>, Refusal> {
    let mut chords = Vec::new();
    for ring in loops {
        for i in 0..ring.len() {
            let [a, b] = [ring[i], ring[(i + 1) % ring.len()]];
            if a.mesh != b.mesh || a.uv.map(f64::to_bits) != b.uv.map(f64::to_bits) {
                chords.push([a, b]);
            }
        }
    }
    let span = |c: &[Node; 2]| [c[0].uv[0].min(c[1].uv[0]), c[0].uv[0].max(c[1].uv[0])];
    chords.sort_by(|a, b| span(a)[0].total_cmp(&span(b)[0]));
    let orient =
        |a: Uv, b: Uv, c: Uv| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    let within = |a: Uv, b: Uv, c: Uv| {
        (a[0].min(b[0])..=a[0].max(b[0])).contains(&c[0])
            && (a[1].min(b[1])..=a[1].max(b[1])).contains(&c[1])
    };
    let mut crossing = BTreeSet::new();
    let mut tests = 0u64;
    for (i, p) in chords.iter().enumerate() {
        let reach = span(p)[1];
        for q in chords[i + 1..].iter().take_while(|q| span(q)[0] <= reach) {
            tests += 1;
            let shared = |n: &Node| {
                q.iter()
                    .any(|m| m.mesh == n.mesh && m.uv.map(f64::to_bits) == n.uv.map(f64::to_bits))
            };
            if p.iter().any(shared) {
                continue;
            }
            let [p0, p1, q0, q1] = [p[0].uv, p[1].uv, q[0].uv, q[1].uv];
            let d = [
                orient(q0, q1, p0),
                orient(q0, q1, p1),
                orient(p0, p1, q0),
                orient(p0, p1, q1),
            ];
            let proper = d[0] * d[1] < 0.0 && d[2] * d[3] < 0.0;
            let touching = (d[0] == 0.0 && within(q0, q1, p0))
                || (d[1] == 0.0 && within(q0, q1, p1))
                || (d[2] == 0.0 && within(p0, p1, q0))
                || (d[3] == 0.0 && within(p0, p1, q1));
            if proper || touching {
                for chord in [p, q] {
                    let [a, b] = [chord[0].mesh, chord[1].mesh];
                    crossing.insert([a.min(b), a.max(b)]);
                }
            }
        }
    }
    dec.charge_traversal(tests + chords.len() as u64)?;
    Ok(crossing.into_iter().collect())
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

struct Omission {
    kind: &'static str,
    name: String,
    reason: Refusal,
}

fn omit(
    omissions: &mut Vec<Omission>,
    kind: &'static str,
    name: &str,
    reason: Refusal,
) -> Result<(), Refusal> {
    if control(&reason) {
        return Err(reason);
    }
    omissions.push(Omission {
        kind,
        name: name.into(),
        reason,
    });
    Ok(())
}

/// Preview one admitted native definition in its source-body coordinates.
/// Assembly placement remains in the source document, not in this body-local
/// preview. The returned triangles have no watertightness or deviation claim.
/// If a retained trim cannot be drawn, returns the usable faces and shared
/// edges and logs the omissions. Draw the edges even when `triangles` is
/// empty: some admitted bodies have a visible boundary but no drawable face.
/// This preview never certifies a body.
///
/// A face whose every boundary runs out along its edges and back over the
/// same trace has no area, so it is left out of the face set, and the log
/// says so.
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
    let preview = preview_body(import, index, options, dec);
    if preview.is_ok() {
        let body = import.bodies()[index].definition();
        let (_, trims) = body_trims(import, body.name());
        let mut log = std::io::stderr().lock();
        for face in body.shells().iter().flat_map(|shell| &shell.faces) {
            if sliver(import, body.name(), face, &trims) {
                let _ = writeln!(
                    log,
                    "native preview dropped face {}: its boundary runs out and back along one trace, so it has no area to draw",
                    face.name,
                );
            }
        }
    }
    preview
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
        let mut omissions = Vec::new();
        let drawn = refund_on_refusal(|| build(import, index, &coarser, &mut omissions, dec));
        let mesh = match drawn {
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
            && let Some(omitted) = omissions.pop()
        {
            return Err(omitted.reason);
        }
        let mut log = std::io::stderr().lock();
        if let Some(reason) = &limit {
            let _ = writeln!(
                log,
                "native preview drawn at {scale} times the chord target: {}: {}",
                reason.code, reason.detail,
            );
        }
        for omitted in omissions {
            let _ = writeln!(
                log,
                "native preview omitted {} {}: {}: {}",
                omitted.kind, omitted.name, omitted.reason.code, omitted.reason.detail,
            );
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
/// none can be split. A shell that shows the sense flags of its faces to be
/// wrong is then drawn again without them, and kept if it no longer does.
fn build(
    import: &TolerantImport,
    index: usize,
    options: &PreviewOptions,
    omissions: &mut Vec<Omission>,
    dec: &mut Decider,
) -> Result<PreviewMesh<String, String>, Refusal> {
    let mut kept = Kept::default();
    let mut round = 0;
    let mut settled = false;
    loop {
        omissions.clear();
        let mut requests = BTreeMap::new();
        let splitting = round < SPLIT_ROUNDS;
        let (mesh, doubted) = build_once(
            import,
            index,
            options,
            omissions,
            (&mut kept, splitting.then_some(&mut requests)),
            dec,
        )?;
        let mut added = false;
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
        if added {
            round += 1;
        } else if settled || doubted.is_empty() {
            return Ok(mesh);
        } else {
            // Shells still in doubt with their faces read the other way take
            // the flags as the file has them.
            settled = !kept.misread.is_empty();
            kept.misread = if settled {
                kept.misread.difference(&doubted).copied().collect()
            } else {
                doubted
            };
        }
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
    /// Each face's carrier, by its place in the body.
    carriers: BTreeMap<usize, Carrier>,
    /// Where an edge's sample lies on a face: by face, boundary, use and
    /// fraction.
    places: BTreeMap<(usize, usize, usize, u64), Uv>,
    /// The shells whose sense flags are read as wrong. See [`misread`].
    misread: BTreeSet<usize>,
}

/// What earlier rounds left, and where a round may ask for more samples.
type Splits<'a> = (&'a mut Kept, Option<&'a mut BTreeMap<String, Vec<f64>>>);

fn build_once(
    import: &TolerantImport,
    index: usize,
    options: &PreviewOptions,
    omissions: &mut Vec<Omission>,
    (kept, mut requests): Splits<'_>,
    dec: &mut Decider,
) -> Result<(PreviewMesh<String, String>, BTreeSet<usize>), Refusal> {
    let body = import.bodies()[index].definition();
    let (first_trim, face_trims) = body_trims(import, body.name());
    let mut mesh = PreviewMesh::default();
    let vertices = body
        .vertices()
        .iter()
        .map(|vertex| push(&mut mesh, point(&vertex.source.point)?, options))
        .collect::<Result<Vec<_>, _>>()?;
    // An edge that bounds a loop alone, or with one other, must not be drawn
    // as one chord: the loop would enclose nothing.
    let mut pieces = vec![1; body.edges().len()];
    for boundary in body
        .shells()
        .iter()
        .flat_map(|shell| &shell.faces)
        .flat_map(|face| &face.loops)
    {
        for usage in &boundary.edges {
            pieces[usage.edge] = pieces[usage.edge].max(match boundary.edges.len() {
                1 => 4,
                2 => 2,
                _ => 1,
            });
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
            let carrier = if straight {
                EdgeCarrier::Line(ends.map(|index| mesh.positions[index]))
            } else {
                let source_id = edge
                    .name
                    .strip_prefix('#')
                    .and_then(|name| name.parse().ok());
                let curve = match source_id
                    .map(|entity| import.parsed_source().topology(entity, dec))
                    .transpose()
                    .map_err(|error| failure(format!("{error:?}")))?
                {
                    Some(Topology::Edge {
                        curve: Some(curve), ..
                    }) => import.native_curve(curve),
                    _ => None,
                }
                .ok_or_else(|| failure("active edge has no retained native carrier"))?
                .for_display(dec)
                .map(Box::new)
                .map_err(source_error)?;
                let first = trim.samples.first().unwrap().curve.parameters[0];
                let last = trim.samples.last().unwrap().curve.parameters[0];
                EdgeCarrier::Native(
                    curve,
                    if trim.forward {
                        [first, last]
                    } else {
                        [last, first]
                    },
                )
            };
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
            omit(omissions, "edge", &edge.name, reason)?;
            row.clear();
            continue;
        }
        // The edge ends at its shared vertices, not at the curve's own ends.
        let inner = row.len() - 1;
        let mut samples = vec![(0.0, ends[0])];
        for &(fraction, point) in &row[1..inner] {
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
    let mut drawn = Vec::new();
    // Each shell's drawn faces, and whether it drew them all.
    let mut shells = vec![(Vec::new(), true); body.shells().len()];
    let faces = body.shells().iter().enumerate();
    let faces = faces.flat_map(|(shell, faces)| faces.faces.iter().map(move |face| (shell, face)));
    for (face_index, (shell, face)) in faces.enumerate() {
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
            let source_id = face
                .name
                .strip_prefix('#')
                .and_then(|name| name.parse().ok());
            let surface = match source_id
                .map(|entity| import.parsed_source().topology(entity, dec))
                .transpose()
                .map_err(|error| failure(format!("{error:?}")))?
            {
                Some(Topology::Face {
                    surface: Some(surface),
                    ..
                }) => import.native_surface(surface),
                _ => None,
            };
            let chord = options.chord_tolerance.to_f64_nearest();
            // The misses of a face that bends one way all add up to one side.
            // Drawn at the whole chord target, its volume would be off by the
            // target over all of its area.
            let target = chord * 0.25;
            let carrier = match kept.carriers.entry(face_index) {
                Entry::Occupied(entry) => entry.into_mut(),
                Entry::Vacant(entry) => entry.insert(match surface {
                    Some(source) => {
                        let surface = Box::new(source.for_display(dec).map_err(source_error)?);
                        let open = Carrier::Native(surface, [None; 2]);
                        let closed = seams(source, &open, chord * 0.125, dec)?;
                        let Carrier::Native(surface, _) = open else {
                            unreachable!()
                        };
                        Carrier::Native(surface, closed)
                    }
                    None => Carrier::Inferred(SourceChart::new(&face.surface, dec)?),
                }),
            };
            let carrier = &*carrier;
            // Declared periods, and one turn of each closed spline axis.
            let periods: [Option<f64>; 2] = match carrier {
                Carrier::Native(surface, seams) => std::array::from_fn(|axis| {
                    surface.periods()[axis].or(seams[axis].map(|[_, width]| width))
                }),
                Carrier::Inferred(surface) => surface.periodic().map(|turns| turns.then_some(1.0)),
            };
            let turns = match carrier {
                Carrier::Native(surface, _) => surface.periods().map(|period| period.is_some()),
                Carrier::Inferred(_) => [true; 2],
            };
            let mut boundaries = Vec::new();
            for (boundary_index, boundary) in face.loops.iter().enumerate() {
                if boundary.edges.is_empty() {
                    continue;
                }
                let trim_rows = face_trims
                    .get(&(face.name.as_str(), boundary_index))
                    .ok_or_else(|| failure("native trim evidence is missing"))?;
                let mut nodes: Vec<Node> = Vec::new();
                // One look over the whole face for each boundary.
                let mut scanned = false;
                let mut left: Option<Uv> = None;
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
                    let mut before: Option<(f64, Uv)> = None;
                    // Where the record enters and leaves this edge.
                    let along = usage.forward == boundary.orientation;
                    let recorded_at = |at: f64| {
                        let fraction = if usage.forward == along { at } else { 1.0 - at };
                        trim_seed(trim, fraction).parameters
                    };
                    let enters = recorded_at(0.0);
                    let mut join: Option<Uv> = left
                        .replace(recorded_at(1.0))
                        .map(|left: Uv| std::array::from_fn(|axis| enters[axis] - left[axis]));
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
                            before = Some((fraction, node.uv));
                            continue;
                        }
                        let seed = trim_seed(
                            trim,
                            if usage.forward {
                                fraction
                            } else {
                                1.0 - fraction
                            },
                        );
                        let place = (face_index, boundary_index, usage_index, fraction.to_bits());
                        let known = kept.places.get(&place).copied();
                        let mut uv = match (carrier, known) {
                            (_, Some(uv)) => uv,
                            (Carrier::Native(display, _), None) => {
                                let target = mesh.positions[index];
                                let project = |start, dec: &mut Decider| {
                                    display.project(target, start, dec).map_err(source_error)
                                };
                                let mut projection = project(Some(seed), dec)?;
                                // The evidence keeps the start of a search that
                                // failed. The node before this one, or the
                                // nearest of a grid, can still lead to the point.
                                if projection.residual_mm > chord {
                                    let near = nodes.last().map_or(seed.parameters, |node| node.uv);
                                    let previous = nodes
                                        .last()
                                        .and_then(|node| display.location(node.uv).ok());
                                    if previous.is_some() {
                                        let other = project(previous, dec)?;
                                        if other.residual_mm < projection.residual_mm {
                                            projection = other;
                                        }
                                    }
                                    if projection.residual_mm > chord
                                        && !scanned
                                        && let Some(source) = surface
                                    {
                                        scanned = true;
                                        let start = nearest_place(source, display, target, dec)?;
                                        let other = project(start, dec)?;
                                        if other.residual_mm < projection.residual_mm {
                                            projection = other;
                                        }
                                    }
                                    projection.location.parameters = display
                                        .align_parameters(projection.location.parameters, near);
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
                        kept.places.insert(place, uv);
                        // The record has so few samples along a thread that they
                        // can skip a turn. A trim runs on without a jump from
                        // one node to the next, and from one edge to the next
                        // but for what the record jumps there, at a pole.
                        if let Some(previous) = nodes.last() {
                            for (axis, period) in periods.iter().enumerate() {
                                if let Some(period) = *period {
                                    // The record does not follow a spline
                                    // round its seam, so its jumps there
                                    // mean nothing.
                                    let jump =
                                        join.filter(|_| turns[axis]).map_or(0.0, |join| join[axis]);
                                    let expected = previous.uv[axis] + jump;
                                    uv[axis] += ((expected - uv[axis]) / period).round() * period;
                                }
                            }
                        }
                        join = None;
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
                            && bends(carrier, [from, uv], periods, target, dec)?
                        {
                            requests
                                .entry(edge.name.clone())
                                .or_default()
                                .push((start + fraction) * 0.5);
                        }
                        before = Some((fraction, uv));
                        nodes.push(Node { uv, mesh: index });
                    }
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
                boundaries.push((nodes, tolerance));
            }
            // Every face is built again with the splits asked for so far.
            if requests.as_ref().is_some_and(|asked| !asked.is_empty()) {
                return Ok(None);
            }
            let natural = import
                .evidence()
                .native_domains
                .iter()
                .find(|domain| domain.body == body.name() && domain.face == face.name);
            let mut poles = face.loops.iter().filter_map(|boundary| boundary.vertex);
            let vertex = poles.next().filter(|_| poles.next().is_none()).map(|i| {
                (
                    vertices[i],
                    body.vertices()[i].tolerance_mm().to_f64_nearest(),
                )
            });
            draw(
                Region {
                    name: &face.name,
                    same_sense: face.same_sense,
                    boundaries,
                    vertex,
                    natural: natural.map(|domain| domain.bounds),
                    periods,
                    limits: surface
                        .map_or([None; 2], |source| [limits(source, 0), limits(source, 1)]),
                    // A vertex of a tolerant body is where its edges were made to
                    // meet, up to its tolerance away from each face's carrier.
                    // The projection above has bounded that miss. An inferred
                    // carrier takes its parameters from the trim evidence without
                    // a projection, and is measured as it was.
                    off_carrier_nodes: matches!(carrier, Carrier::Native(..)),
                    skip_collapsed: natural.is_some() || !collapsed_vertices.is_empty(),
                    target,
                    misread: kept.misread.contains(&shell),
                },
                carrier,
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
            )
        };
        match face_mesh(&mut mesh, dec) {
            Ok(None) => {}
            Ok(Some(face)) => {
                shells[shell].0.push((drawn.len(), face));
                drawn.push(face);
            }
            Err(reason) => {
                shells[shell].1 = false;
                omit(omissions, "face", &face.name, reason)?;
                mesh.positions.truncate(start.0);
                mesh.triangles.truncate(start.1);
                mesh.faces.truncate(start.2);
            }
        }
    }
    let mut doubted = BTreeSet::new();
    if drawn.len() == mesh.faces.len() {
        face_alike(&mut mesh, &drawn);
        for (shell, (faces, whole)) in shells.iter().enumerate() {
            // A solid's shells after its first bound its voids.
            let void = body.declared_solid() && shell > 0;
            let read = (void, kept.misread.contains(&shell));
            if *whole && misread(&mesh, faces, read, dec)? {
                doubted.insert(shell);
            }
        }
    }
    dec.check_deadline()?;
    Ok((mesh, doubted))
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
        let mut omissions = Vec::new();
        let mesh = build(
            &import,
            0,
            &PreviewOptions::default(),
            &mut omissions,
            &mut Decider::default(),
        )
        .unwrap();
        assert!(omissions.is_empty());
        assert!(mesh.faces.is_empty() && mesh.triangles.is_empty());
        assert_eq!(mesh.edges.len(), 1);
    }
}
