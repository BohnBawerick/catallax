//! Where the two boundaries meet: the points at which an edge of one body
//! goes through a face of the other, and the curves two faces share between
//! those points.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Outcome, Rational, Real, Refusal, StrictSign};
use catallax_shapes::{Circle, Curve, Line, Point3, Surface};

use super::geometry::{
    FLATTEST, Implicit, Meeting, Path, V, add, cross, distance, dot, lerp, meetings, mul, norm,
    number, sub, unit,
};
use super::operand::{ChartJoins, Operand, OperandEdge, Place};
use super::{CHART_JOIN, Sections, Settings, Side, Vertices, refuse};
use crate::fillet::numerical::native::{
    Samples, exact_vector, perpendicular, quintic, real_vector,
};

/// An edge of one body going through a face of the other.
#[derive(Clone, Debug)]
pub(super) struct Crossing {
    /// The body the edge is of.
    pub side: Side,
    pub edge: usize,
    /// The edge's parameter at the crossing.
    pub at: f64,
    /// The vertex made here.
    pub vertex: usize,
    /// The chart ruling of that face the crossing is on, and the ruling's
    /// parameter there.
    pub chart: Option<(usize, f64)>,
}

/// One edge of a shared curve.
pub(super) struct Segment {
    pub curve: Curve,
    /// The parameters at the segment's two ends, where they are known
    /// without asking the curve.
    pub parameters: Option<[Rational; 2]>,
    /// Points of the segment from its start to its end, both included.
    pub samples: Vec<V>,
}

impl Segment {
    /// A point near the middle of the segment and the direction of travel
    /// there.
    pub(super) fn middle(&self) -> (V, V) {
        let count = self.samples.len();
        if count == 2 {
            return (
                lerp(self.samples[0], self.samples[1], 0.5),
                sub(self.samples[1], self.samples[0]),
            );
        }
        let at = count / 2;
        (
            self.samples[at],
            sub(self.samples[(at + 1).min(count - 1)], self.samples[at - 1]),
        )
    }
}

/// A curve a face of the target and a face of the tool share, from one
/// vertex to another, as a chain of edges.
pub(super) struct Chord {
    /// The target's face and the tool's face.
    pub faces: [usize; 2],
    /// The vertices along the chain.
    pub chain: Vec<usize>,
    /// One segment between each two vertices of the chain.
    pub segments: Vec<Segment>,
    /// For each end of the chain, the body whose edge was crossed there and
    /// the loop and place of the use the chord leaves from. `None` for a
    /// closed curve that crosses no edge: its chain ends where it starts.
    pub ends: Option<[FaceUses; 2]>,
    /// The chart ruling of each operand that the whole curve lies along.
    pub rulings: [Option<usize>; 2],
}

type FaceUses = [Option<(usize, usize)>; 2];

/// One end of a shared curve, before the curve is known.
struct End {
    point: V,
    /// The direction the curve leaves the end in, into both faces.
    inward: V,
    used: bool,
    /// The rim crossing the end is at, by its place among the crossings.
    hit: Option<usize>,
    /// Whether the end is at the apex of one of the two surfaces, which has no
    /// normal there.
    apex: bool,
}

/// A box round the piece of a path between two parameters.
pub(super) fn path_box(path: &Path, [a, b]: [f64; 2], slack: f64) -> [V; 2] {
    const PIECES: usize = 32;
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    for i in 0..=PIECES {
        let p = path.point(a + (b - a) * i as f64 / PIECES as f64);
        for axis in 0..3 {
            low[axis] = low[axis].min(p[axis]);
            high[axis] = high[axis].max(p[axis]);
        }
    }
    // Between two samples the path strays from them by half the length of
    // the piece at most.
    let bulge = 0.5 * path.speed() * (b - a).abs() / PIECES as f64 + slack;
    [
        low.map(|value| value - bulge),
        high.map(|value| value + bulge),
    ]
}

pub(super) fn boxes_apart(a: &[V; 2], b: &[V; 2]) -> bool {
    (0..3).any(|axis| a[0][axis] > b[1][axis] || b[0][axis] > a[1][axis])
}

fn projection(path: &Path, range: [f64; 2], origin: V, axis: V) -> [f64; 2] {
    let project = |p| dot(sub(p, origin), axis);
    match path {
        Path::Line { .. } => {
            let [a, b] = range.map(|t| project(path.point(t)));
            [a.min(b), a.max(b)]
        }
        Path::Circle(circle) => {
            let height = project(circle.center);
            let reach = circle.radius * libm::hypot(dot(circle.x, axis), dot(circle.y, axis));
            [height - reach, height + reach]
        }
        Path::Ellipse { .. } | Path::Spline { .. } => {
            let [low, high] = path_box(path, range, 0.0);
            let endpoint = |i, upper| {
                if (axis[i] >= 0.0) == upper {
                    high[i]
                } else {
                    low[i]
                }
            };
            [false, true].map(|upper| project(std::array::from_fn(|i| endpoint(i, upper))))
        }
    }
}

fn axial_span(operand: &Operand, face: usize, origin: V, axis: V) -> [f64; 2] {
    operand
        .charts(face)
        .iter()
        .flat_map(|&chart| operand.faces[chart].loops.iter().flatten())
        .map(|(edge, _)| &operand.edges[*edge])
        .filter(|edge| !edge.chart_only)
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], edge| {
            let [a, b] = projection(&edge.path, edge.range, origin, axis);
            [lo.min(a - edge.tolerance), hi.max(b + edge.tolerance)]
        })
}

fn spans_apart([a, b]: [f64; 2], [c, d]: [f64; 2], margin: f64) -> bool {
    c - b > margin || a - d > margin
}

fn radial(path: &Path, range: [f64; 2], origin: V, axis: V) -> Option<[f64; 2]> {
    let across = |p: V| {
        let v = sub(p, origin);
        sub(v, mul(axis, dot(v, axis)))
    };
    match path {
        Path::Line { .. } => {
            let [a, b] = range.map(|t| across(path.point(t)));
            let ab = sub(b, a);
            let square = dot(ab, ab);
            let fraction = if square > 0.0 {
                (-dot(a, ab) / square).clamp(0.0, 1.0)
            } else {
                0.0
            };
            Some([norm(add(a, mul(ab, fraction))), norm(a).max(norm(b))])
        }
        Path::Circle(circle) => {
            let offset = norm(across(circle.center));
            let normal = cross(circle.x, circle.y);
            Some([
                (circle.radius * dot(normal, axis).abs() - offset).max(0.0),
                circle.radius + offset,
            ])
        }
        Path::Ellipse { .. } | Path::Spline { .. } => None,
    }
}

/// Fitted target faces whose sections with the tool a certified finite
/// record supplies: the tool edges that go through them, found on the
/// defining surfaces. Their shared curves are stepped on local carrier
/// readings between those ends; nothing is searched on them.
#[derive(Default)]
pub(super) struct Certified {
    /// Physical faces of the target.
    pub faces: BTreeSet<usize>,
    /// A tool edge, the target face it goes through, and the point.
    pub crossings: Vec<(usize, usize, V)>,
    /// The clipped arc count of a rolling face against each tool face.
    pub arcs: BTreeMap<[usize; 2], usize>,
}

/// What refuses where the construction would have to cut a fitted face.
fn fitted_face(face: &super::operand::OperandFace) -> Refusal {
    let carrier = match &face.surface {
        Surface::BSpline(catallax_shapes::SplineSupport::RationalAtlas(atlas)) => {
            format!("a rational atlas with {} charts", atlas.charts().len())
        }
        _ => "a spline carrier".to_owned(),
    };
    refuse(
        "boolean.tolerant-fitted-face",
        format!(
            "cannot exclude face {} ({carrier}) by bounds; the Boolean needs a signed distance on the defining surface",
            face.key
        ),
    )
}

/// A face of the tool that lies in the plane of a face of the target, with
/// its whole boundary inside that face: where a boss stands on a face, or a
/// cut starts flush with one.
pub(super) struct Contact {
    /// The target's face and the tool's face.
    pub faces: [usize; 2],
    /// Whether the material of both bodies is on the same side of the
    /// plane.
    pub same: bool,
}

/// Whether two edges are farther apart than `margin` everywhere: the least
/// distance from samples of the first to the second, less half the spacing
/// of the samples, with the samples made denser until that says so or a
/// sample is within the margin.
fn paths_apart(
    (a, ar): (&Path, [f64; 2]),
    (b, br): (&Path, [f64; 2]),
    margin: f64,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    if matches!(a, Path::Line { .. }) && matches!(b, Path::Line { .. }) {
        dec.charge_work(1)?;
        let [p, q] = ar.map(|t| a.point(t));
        let [r, s] = br.map(|t| b.point(t));
        let u = sub(q, p);
        let v = sub(s, r);
        let normal = cross(u, v);
        let square = dot(normal, normal);
        if square > 0.0 {
            let between = sub(r, p);
            let ta = dot(cross(between, v), normal) / square;
            let tb = dot(cross(between, u), normal) / square;
            if (0.0..=1.0).contains(&ta) && (0.0..=1.0).contains(&tb) {
                return Ok(dot(between, normal).abs() > margin * square.sqrt());
            }
        }
        return Ok([p, q].into_iter().all(|p| b.nearest(p, br).0 > margin)
            && [r, s].into_iter().all(|p| a.nearest(p, ar).0 > margin));
    }
    if let (Path::Circle(first), Path::Circle(second)) = (a, b) {
        let centers = distance(first.center, second.center);
        if (first.radius - second.radius).abs() > centers + margin
            || centers > first.radius + second.radius + margin
        {
            return Ok(true);
        }
        return chord_paths_apart([a, b], [ar, br], margin, dec);
    }
    for (line, range, arc) in [(a, ar, b), (b, br, a)] {
        if let (Path::Line { .. }, Path::Circle(circle)) = (line, arc) {
            let axis = cross(circle.x, circle.y);
            if spans_apart(
                projection(line, range, circle.center, axis),
                [0.0; 2],
                margin,
            ) || radial(line, range, circle.center, axis)
                .is_some_and(|span| spans_apart(span, [circle.radius; 2], margin))
            {
                return Ok(true);
            }
            return chord_paths_apart([a, b], [ar, br], margin, dec);
        }
    }
    let mut count = 16usize;
    while count <= 16_384 {
        dec.charge_work(1 + count as u64 / 8)?;
        let spacing = 0.5 * a.speed() * (ar[1] - ar[0]).abs() / count as f64;
        let mut least = f64::INFINITY;
        for i in 0..=count {
            let t = ar[0] + (ar[1] - ar[0]) * i as f64 / count as f64;
            least = least.min(b.nearest(a.point(t), br).0);
        }
        if least - spacing > margin {
            return Ok(true);
        }
        if least <= margin {
            return Ok(false);
        }
        count *= 4;
    }
    Ok(false)
}

fn chord_paths_apart(
    paths: [&Path; 2],
    ranges: [[f64; 2]; 2],
    margin: f64,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let mut pending = vec![(ranges, 0)];
    while let Some((ranges, depth)) = pending.pop() {
        dec.charge_work(1)?;
        let endpoints = std::array::from_fn::<_, 2, _>(|i| ranges[i].map(|t| paths[i].point(t)));
        let errors = std::array::from_fn::<_, 2, _>(|i| match paths[i] {
            Path::Circle(circle) => {
                let span = ranges[i][1] - ranges[i][0];
                circle.radius * span * span / 8.0
            }
            _ => 0.0,
        });
        let directions = endpoints.map(|[p, q]| sub(q, p));
        let chords = std::array::from_fn::<_, 2, _>(|i| Path::Line {
            origin: endpoints[i][0],
            direction: directions[i],
        });
        if directions.iter().all(|&d| dot(d, d) > 0.0)
            && paths_apart(
                (&chords[0], [0.0, 1.0]),
                (&chords[1], [0.0, 1.0]),
                margin + errors[0] + errors[1],
                dec,
            )?
        {
            continue;
        }
        if depth == 32
            || (0..2).any(|i| {
                endpoints[i]
                    .iter()
                    .any(|&point| paths[1 - i].nearest(point, ranges[1 - i]).0 <= margin)
            })
        {
            return Ok(false);
        }
        let split = usize::from(errors[1] > errors[0]);
        let [lo, hi] = ranges[split];
        let mid = 0.5 * (lo + hi);
        let (mut left, mut right) = (ranges, ranges);
        left[split] = [lo, mid];
        right[split] = [mid, hi];
        pending.extend([(right, depth + 1), (left, depth + 1)]);
    }
    Ok(true)
}

/// How far a point of a face's surface can be from where the face's own
/// boundary says the face is.
fn face_slack(operand: &Operand, face: usize, floor: f64) -> f64 {
    let widest = operand.faces[face]
        .loops
        .iter()
        .flatten()
        .map(|(edge, _)| operand.edges[*edge].tolerance)
        .fold(0.0, f64::max);
    floor + 2.0 * widest
}

/// The faces of the tool that lie in a face of the target.
///
/// Two planar faces in one plane are a contact when the tool's face has one
/// loop and that loop is inside the target's face, clear of its boundary,
/// with none of the target face's boundary inside it. Two such faces that
/// are apart are nothing. Any other two refuse: their boundaries cross or
/// nest in a way this construction does not cut.
pub(super) fn contacts(
    operands: [&Operand; 2],
    settings: &Settings,
    dec: &mut Decider,
) -> Result<Vec<Contact>, Refusal> {
    let [target, tool] = operands;
    let mut found = Vec::new();
    let [target_runs, tool_runs] =
        operands.map(|operand| physical_runs(operand, settings.joins(), dec));
    let by_face = |operand: &Operand, runs: &[PhysicalRun]| {
        let mut by_face = vec![Vec::new(); operand.faces.len()];
        for (index, run) in runs.iter().enumerate() {
            for &(face, ..) in &operand.edges[run.parts[0].0].uses {
                by_face[face].push(index);
            }
        }
        by_face
    };
    let target_by_face = by_face(target, &target_runs);
    let tool_by_face = by_face(tool, &tool_runs);
    for (face, target_face) in target.faces.iter().enumerate() {
        let (Some(Implicit::Plane { origin, normal }), Surface::Plane(target_plane)) =
            (&target_face.implicit, &target_face.surface)
        else {
            continue;
        };
        for (tool_index, tool_face) in tool.faces.iter().enumerate() {
            let (
                Some(Implicit::Plane {
                    origin: tool_origin,
                    normal: tool_normal,
                }),
                Surface::Plane(tool_plane),
            ) = (&tool_face.implicit, &tool_face.surface)
            else {
                continue;
            };
            dec.charge_work(1)?;
            if settings.measured {
                // Two planes the tolerances cannot tell apart over the
                // tool's face are one plane.
                let Some((edge, _)) = tool_face.loops.iter().flatten().next() else {
                    continue;
                };
                let slack = face_slack(target, face, settings.floor);
                let span = distance(tool_face.bounds[0], tool_face.bounds[1]);
                let at = tool.edges[*edge].path.point(tool.edges[*edge].range[0]);
                if norm(cross(*normal, *tool_normal)) * span > slack
                    || dot(sub(at, *origin), *normal).abs() > slack
                {
                    continue;
                }
            } else if norm(cross(*normal, *tool_normal)) > 1e-9
                || dot(sub(*tool_origin, *origin), *normal).abs() > settings.floor
                || !matches!(
                    dec.sign(&target_plane.normal.cross(&tool_plane.normal).norm_squared()),
                    Outcome::ProvenCoincident(_)
                )
                || !matches!(
                    dec.sign(
                        &tool_plane
                            .origin
                            .minus(&target_plane.origin)
                            .dot(&target_plane.normal)
                    ),
                    Outcome::ProvenCoincident(_)
                )
            {
                continue;
            }
            let crossing = || {
                refuse(
                    "boolean.tolerant-contact",
                    format!(
                        "faces {} and {} lie in one plane, and their boundaries cross, touch or nest in a way this construction does not cut",
                        target_face.key, tool_face.key
                    ),
                )
            };
            let target_edges = &target_by_face[face];
            let tool_edges = &tool_by_face[tool_index];
            let mut apart = true;
            'pairs: for &own in target_edges {
                for &other in tool_edges {
                    let own = &target_runs[own];
                    let other = &tool_runs[other];
                    if !paths_apart(
                        (&tool.edges[other.parts[0].0].path, other.range),
                        (&target.edges[own.parts[0].0].path, own.range),
                        settings.floor + 2.0 * own.slack(target) + 2.0 * other.slack(tool),
                        dec,
                    )? {
                        apart = false;
                        break 'pairs;
                    }
                }
            }
            if !apart {
                return Err(crossing());
            }
            // No two boundary edges meet, so each edge is wholly inside the
            // other face or wholly outside it, and its middle says which.
            let middle = |operand: &Operand, run: &PhysicalRun| {
                operand.edges[run.parts[0].0]
                    .path
                    .point(0.5 * (run.range[0] + run.range[1]))
            };
            let mut inside = 0;
            for edge in tool_edges {
                if target.place(
                    face,
                    middle(tool, &tool_runs[*edge]),
                    settings.floor,
                    &settings.tolerance,
                    dec,
                )? == Place::Inside
                {
                    inside += 1;
                }
            }
            let mut covered = 0;
            for edge in target_edges {
                if tool.place(
                    tool_index,
                    middle(target, &target_runs[*edge]),
                    settings.floor,
                    &settings.tolerance,
                    dec,
                )? == Place::Inside
                {
                    covered += 1;
                }
            }
            if inside == 0 && covered == 0 {
                continue;
            }
            if tool_edges.is_empty()
                || inside != tool_edges.len()
                || covered != 0
                || tool_face.loops.len() != 1
            {
                return Err(crossing());
            }
            let at = middle(tool, &tool_runs[tool_edges[0]]);
            let (Some(own), Some(other)) = (target.normal(face, at), tool.normal(tool_index, at))
            else {
                return Err(crossing());
            };
            found.push(Contact {
                faces: [face, tool_index],
                same: dot(own, other) > 0.0,
            });
        }
    }
    Ok(found)
}

/// One physical edge, possibly split into pieces at chart joins.
pub(super) struct PhysicalRun {
    pub(super) parts: Vec<(usize, f64)>,
    range: [f64; 2],
    closed: bool,
}

impl PhysicalRun {
    fn slack(&self, operand: &Operand) -> f64 {
        self.parts
            .iter()
            .map(|&(edge, _)| operand.edges[edge].tolerance)
            .fold(0.0, f64::max)
    }
}

pub(super) fn physical_runs(
    operand: &Operand,
    joins: ChartJoins,
    dec: &mut Decider,
) -> Vec<PhysicalRun> {
    let mut join = vec![false; operand.vertices.len()];
    let mut at_vertex = vec![Vec::new(); operand.vertices.len()];
    for (index, edge) in operand.edges.iter().enumerate() {
        if edge.chart_only {
            edge.ends.into_iter().for_each(|vertex| join[vertex] = true);
        } else if !edge.uses.is_empty() {
            edge.ends
                .into_iter()
                .for_each(|vertex| at_vertex[vertex].push(index));
        }
    }
    let mut seen = BTreeSet::new();
    let mut runs = Vec::new();
    let faces = |index: usize| {
        operand.edges[index]
            .uses
            .iter()
            .map(|&(face, ..)| operand.group_of[face])
            .collect::<BTreeSet<_>>()
    };
    for (index, edge) in operand.edges.iter().enumerate() {
        if edge.chart_only || edge.uses.is_empty() || !seen.insert(index) {
            continue;
        }
        let mut parts = vec![(index, 1.0, 0.0)];
        let mut range = [
            edge.range[0].min(edge.range[1]),
            edge.range[0].max(edge.range[1]),
        ];
        let period = if matches!(edge.path, Path::Circle(_)) {
            std::f64::consts::TAU
        } else {
            0.0
        };
        let face_pair = faces(index);
        let mut read = 0;
        while read < parts.len() {
            let (part, direction, offset) = parts[read];
            read += 1;
            let piece = &operand.edges[part];
            for (vertex, t) in piece.ends.into_iter().zip(piece.range) {
                if !join[vertex] {
                    continue;
                }
                for &next in &at_vertex[vertex] {
                    let candidate = &operand.edges[next];
                    if seen.contains(&next) || faces(next) != face_pair {
                        continue;
                    }
                    let at = candidate.range[usize::from(candidate.ends[1] == vertex)];
                    let end = direction * t + offset;
                    let (direction, phase) = if edge.curve.same_definition(&candidate.curve) {
                        (1.0, 0.0)
                    } else if matches!(joins, ChartJoins::Periodic)
                        && let (Curve::Circle(a), Curve::Circle(b)) =
                            (&edge.curve, &candidate.curve)
                    {
                        if !dec.sign(&(&a.radius_sq - &b.radius_sq)).is_coincident()
                            || !dec
                                .sign(&a.center.minus(&b.center).norm_squared())
                                .is_coincident()
                            || !dec
                                .sign(&a.normal.cross(&b.normal).norm_squared())
                                .is_coincident()
                        {
                            continue;
                        }
                        let direction = match dec.sign(&a.normal.dot(&b.normal)) {
                            Outcome::Proven(StrictSign::Positive) => 1.0,
                            Outcome::Proven(StrictSign::Negative) => -1.0,
                            _ => continue,
                        };
                        let scale = (&a.ref_dir.norm_squared() * &b.ref_dir.norm_squared()).sqrt();
                        let x = a.ref_dir.dot(&b.ref_dir) / scale.clone();
                        let y = a.normal.cross(&a.ref_dir).dot(&b.ref_dir)
                            / (&scale * &a.normal.norm_squared().sqrt());
                        let (Ok(x), Ok(y)) = (number(&x, dec), number(&y, dec)) else {
                            continue;
                        };
                        (direction, libm::atan2(y, x))
                    } else {
                        continue;
                    };
                    let mapped = direction * at + phase;
                    let offset = if period == 0.0 {
                        phase
                    } else {
                        phase + ((end - mapped) / period).round() * period
                    };
                    if (end - direction * at - offset).abs() * edge.path.speed() > CHART_JOIN {
                        continue;
                    }
                    seen.insert(next);
                    parts.push((next, direction, offset));
                    for t in candidate.range {
                        let t = direction * t;
                        range[0] = range[0].min(t + offset);
                        range[1] = range[1].max(t + offset);
                    }
                }
            }
        }
        let closed =
            period != 0.0 && (range[1] - range[0] - period).abs() * edge.path.speed() <= CHART_JOIN;
        runs.push(PhysicalRun {
            parts: parts
                .into_iter()
                .map(|(edge, _, offset)| (edge, offset))
                .collect(),
            range,
            closed,
        });
    }
    runs
}

pub(super) struct PhysicalCrossing {
    side: Side,
    edge: usize,
    origin: String,
    at: f64,
    face: usize,
    point: V,
    /// At the apex of a cone, the directions of the two curves that end
    /// there.
    pub branches: Option<[V; 2]>,
}

fn crossing_point(own: &Operand, edge: usize, other: &Implicit, point: V, reach: f64) -> V {
    let owners: BTreeSet<_> = own.edges[edge]
        .uses
        .iter()
        .map(|&(face, ..)| own.group_of[face])
        .collect();
    let mut surfaces: Vec<_> = owners
        .into_iter()
        .filter_map(|face| own.faces[face].implicit.as_ref())
        .collect();
    surfaces.push(other);
    meeting_point(&surfaces, point, reach).unwrap_or(point)
}

fn separated(
    path: &Path,
    range: [f64; 2],
    other: &Operand,
    face: usize,
    shape: &Implicit,
    margin: f64,
) -> bool {
    let Implicit::Cylinder {
        origin,
        axis,
        radius,
    } = *shape
    else {
        return false;
    };
    radial(path, range, origin, axis).is_some_and(|span| spans_apart(span, [radius; 2], margin))
        || spans_apart(
            projection(path, range, origin, axis),
            axial_span(other, face, origin, axis),
            margin,
        )
}

/// Every point at which an edge of one body goes through a face of the
/// other, each with a new vertex.
///
/// An edge that comes within the margin of a face without going through it,
/// that goes through at too flat an angle, or that goes through within the
/// margin of the face's boundary, refuses: where the two bodies touch
/// without crossing, this construction cannot say what the result is.
///
/// Where a face of the tool lies in a face of the target (`contacts`), the
/// edges of each of the two faces are not read against the other face: they
/// lie in it. An edge of the tool that ends at a vertex of such a face
/// leaves the target's face there, which is not a crossing either.
pub(super) fn crossings(
    operands: [&Operand; 2],
    contacts: &[Contact],
    certified: &Certified,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<Vec<PhysicalCrossing>, Refusal> {
    let mut lying = BTreeSet::new();
    let mut standing = BTreeSet::new();
    for contact in contacts {
        let [face, tool_face] = contact.faces;
        for (edge, _) in operands[0].faces[face].loops.iter().flatten() {
            lying.insert((Side::Target, *edge, tool_face));
        }
        for (edge, _) in operands[1].faces[tool_face].loops.iter().flatten() {
            lying.insert((Side::Tool, *edge, face));
            for vertex in operands[1].edges[*edge].ends {
                standing.insert((vertex, face));
            }
        }
    }
    let mut found = Vec::new();
    for side in [Side::Target, Side::Tool] {
        let (own, other) = (operands[side as usize], operands[side.other() as usize]);
        for run in physical_runs(own, settings.joins(), dec) {
            let mut places = Vec::new();
            dec.charge_work(1)?;
            let edge = &own.edges[run.parts[0].0];
            let [low, high] = run.range;
            let margin = settings.floor + 2.0 * run.slack(own);
            let pad = if run.closed {
                4.0 * margin / (FLATTEST * edge.path.speed())
            } else {
                0.0
            };
            let search = [low - pad, high + pad];
            let bounds = path_box(&edge.path, run.range, margin);
            for face in other.physical_faces() {
                if run
                    .parts
                    .iter()
                    .all(|&(idx, _)| lying.contains(&(side, idx, face)))
                    || boxes_apart(&bounds, &other.physical_bounds(face))
                    || side == Side::Tool && certified.faces.contains(&face)
                {
                    continue;
                }
                let operand_face = &other.faces[face];
                let implicit = operand_face
                    .implicit
                    .as_ref()
                    .ok_or_else(|| fitted_face(operand_face))?;
                if separated(&edge.path, run.range, other, face, implicit, margin) {
                    continue;
                }
                let mut met = Vec::new();
                for hit in meetings(&edge.path, search, implicit, margin, FLATTEST, dec)? {
                    match hit {
                        Meeting::Through { at } => {
                            // A closed edge is searched a little past both
                            // ends, so a crossing at its seam is found on
                            // one side of it or on both. It is one crossing.
                            let mut at = at;
                            if run.closed {
                                let turn = high - low;
                                let point = edge.path.point(at);
                                if met.iter().any(|&(other, found): &(f64, V)| {
                                    (at - other).abs() > 0.5 * turn
                                        && distance(point, found) <= margin
                                }) {
                                    continue;
                                }
                                met.push((at, point));
                                at = low + (at - low).rem_euclid(turn);
                            }
                            // An edge of the tool that starts on a face the
                            // tool stands on can go through that face within
                            // the face's own slack.
                            if settings.measured
                                && side == Side::Tool
                                && run.parts.iter().any(|&(idx, offset)| {
                                    let piece = &own.edges[idx];
                                    piece.ends.into_iter().zip(piece.range).any(|(vertex, t)| {
                                        standing.contains(&(vertex, face))
                                            && (t + offset - at).abs() * edge.path.speed()
                                                <= 4.0 * face_slack(other, face, settings.floor)
                                    })
                                })
                            {
                                continue;
                            }
                            let point = edge.path.point(at);
                            match other.physical_place(
                                face,
                                point,
                                margin,
                                &settings.tolerance,
                                dec,
                            )? {
                                Place::Outside => {}
                                Place::Inside => {
                                    // The part whose range holds the
                                    // parameter, or comes nearest to.
                                    let inside = |&(idx, offset): &(usize, f64)| {
                                        let [a, b] = own.edges[idx].range;
                                        (at - a.min(b) - offset).min(a.max(b) + offset - at)
                                    };
                                    let &(index, offset) = run
                                        .parts
                                        .iter()
                                        .max_by(|a, b| inside(a).total_cmp(&inside(b)))
                                        .expect("a physical run has a part");
                                    places.push((at, point));
                                    found.push(PhysicalCrossing {
                                        side,
                                        edge: index,
                                        origin: own.edges[index].origin.clone(),
                                        at: at - offset,
                                        face,
                                        point: crossing_point(
                                            own,
                                            index,
                                            implicit,
                                            point,
                                            settings.reach,
                                        ),
                                        branches: None,
                                    });
                                }
                                Place::Boundary => {
                                    return Err(refuse(
                                        "boolean.tolerant-contact",
                                        format!(
                                            "edge {} goes through face {} within tolerance of that face's boundary",
                                            edge.key, operand_face.key
                                        ),
                                    ));
                                }
                            }
                        }
                        Meeting::Along { from, to } => {
                            let from = from.max(low);
                            let to = to.min(high);
                            if from > to {
                                continue;
                            }
                            let length = edge.path.speed() * (to - from);
                            let end = run.parts.iter().any(|&(idx, offset)| {
                                let piece = &own.edges[idx];
                                piece.ends.into_iter().zip(piece.range).any(|(vertex, t)| {
                                    (t + offset <= from + CHART_JOIN
                                        || t + offset >= to - CHART_JOIN)
                                        && standing.contains(&(vertex, face))
                                })
                            });
                            if side == Side::Tool && length <= 64.0 * margin / FLATTEST && end {
                                continue;
                            }
                            let count = ((length / 0.05).ceil() as usize).clamp(4, 256);
                            for i in 0..=count {
                                let point = edge
                                    .path
                                    .point(from + (to - from) * i as f64 / count as f64);
                                if other.physical_place(
                                    face,
                                    point,
                                    margin,
                                    &settings.tolerance,
                                    dec,
                                )? != Place::Outside
                                {
                                    return Err(refuse(
                                        "boolean.tolerant-contact",
                                        format!(
                                            "edge {} lies along face {} within tolerance, or meets it at too flat an angle to place the crossing",
                                            edge.key, operand_face.key
                                        ),
                                    ));
                                }
                            }
                        }
                    }
                }
            }
            if !places.is_empty() {
                if !run.closed {
                    places.push((low, edge.path.point(low)));
                    places.push((high, edge.path.point(high)));
                }
                places.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
                if run.closed && places.len() > 1 {
                    places.push(places[0]);
                }
                if places
                    .windows(2)
                    .any(|pair| distance(pair[0].1, pair[1].1) <= margin)
                {
                    return Err(refuse(
                        "boolean.tolerant-contact",
                        format!(
                            "edge {} is crossed within tolerance of an end or another crossing",
                            edge.key
                        ),
                    ));
                }
            }
        }
    }
    let tool = operands[1];
    for &(edge, face, point) in &certified.crossings {
        dec.charge_work(1)?;
        let own = &tool.edges[edge];
        let (gap, at) = own.path.nearest(point, own.range);
        if gap > settings.floor {
            return Err(refuse(
                "boolean.tolerant-section",
                format!(
                    "a certified crossing of tool edge {} is off the edge by {gap:e} mm",
                    own.key
                ),
            ));
        }
        found.push(PhysicalCrossing {
            side: Side::Tool,
            edge,
            origin: own.origin.clone(),
            at,
            face,
            point,
            branches: None,
        });
    }
    if settings.measured {
        for side in [Side::Target, Side::Tool] {
            apex_crossings(operands, side, settings, &mut found, dec)?;
        }
    }
    Ok(found)
}

/// The apexes of one body's cones that lie in a face of the other.
///
/// A cone's apex is a vertex of its face, and a vertex in a face is an
/// interference of its own, as in OpenCASCADE's `BOPAlgo_PaveFiller`
/// (vertex/face). A surface through the apex cuts the cone along two curves
/// that both end there, and leaves it in the two directions the plane that
/// touches the surface there shares with the cone. A surface that shares none
/// only touches the apex and cuts nothing.
fn apex_crossings(
    operands: [&Operand; 2],
    side: Side,
    settings: &Settings,
    found: &mut Vec<PhysicalCrossing>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let (own, other) = (operands[side as usize], operands[side.other() as usize]);
    for face in own.physical_faces() {
        let Some(cone @ Implicit::Cone { apex, .. }) = &own.faces[face].implicit else {
            continue;
        };
        let ruling = own
            .charts(face)
            .iter()
            .flat_map(|&chart| own.faces[chart].loops.iter().flatten())
            .find_map(|&(edge, _)| {
                let ends = own.edges[edge].ends.into_iter().zip(own.edges[edge].range);
                ends.into_iter()
                    .find(|(end, _)| own.faces[face].at_apex(own.vertices[*end]))
                    .map(|(_, at)| (edge, at))
            });
        let Some((edge, at)) = ruling else {
            continue;
        };
        for index in other.physical_faces() {
            dec.charge_work(1)?;
            let Some(surface) = &other.faces[index].implicit else {
                continue;
            };
            let slack = face_slack(other, index, settings.floor);
            if surface.signed(*apex).abs() > slack {
                continue;
            }
            let Some(branches) = surface
                .gradient(*apex)
                .and_then(|normal| cone.branches(normal))
            else {
                continue;
            };
            match other.physical_place(index, *apex, slack, &settings.tolerance, dec)? {
                Place::Outside => {}
                Place::Boundary => {
                    return Err(refuse(
                        "boolean.tolerant-contact",
                        format!(
                            "the point of {} is within tolerance of the boundary of face {}",
                            own.faces[face].key, other.faces[index].key
                        ),
                    ));
                }
                Place::Inside => found.push(PhysicalCrossing {
                    side,
                    edge,
                    origin: own.edges[edge].origin.clone(),
                    at,
                    face: index,
                    point: *apex,
                    branches: Some(branches),
                }),
            }
        }
    }
    Ok(())
}

/// The classified rim crossings on the chart pieces: each on the piece of
/// its rim that holds it, with the vertex made there and the chart of the
/// other body's face it is in.
///
/// Nothing is found here. A chart ruling is read against no face: where a
/// shared curve passes one is read from the curve ([`chords`]).
pub(super) fn assembly_crossings(
    operands: [&Operand; 2],
    hits: Vec<PhysicalCrossing>,
    vertices: &mut Vertices,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<Vec<Crossing>, Refusal> {
    let mut found = Vec::with_capacity(hits.len());
    let by_origin = operands.map(|operand| {
        let mut by_origin = BTreeMap::<&str, Vec<_>>::new();
        for (index, edge) in operand.edges.iter().enumerate() {
            if !edge.uses.is_empty() {
                by_origin
                    .entry(&edge.origin)
                    .or_default()
                    .push((index, edge));
            }
        }
        by_origin
    });
    let none = Vec::new();
    for hit in hits {
        dec.charge_work(1)?;
        let [a, b] = [hit.side as usize, hit.side.other() as usize];
        let pieces = by_origin[a].get(hit.origin.as_str()).unwrap_or(&none);
        // A crossing at the end of a piece, in model distance, is at that
        // end's vertex. Any other is on the piece whose range holds its
        // parameter, and on no other.
        let snapped = pieces.iter().find_map(|&(index, edge)| {
            edge.ends
                .into_iter()
                .zip(edge.range)
                .find(|(end, _)| distance(operands[a].vertices[*end], hit.point) <= CHART_JOIN)
                .map(|(end, at)| (index, at, vertices.of(hit.side, end)))
        });
        let (edge, at, vertex) = match snapped {
            Some(found) => found,
            None => {
                let inside = |edge: &OperandEdge| {
                    (hit.at - edge.range[0].min(edge.range[1]))
                        .min(edge.range[0].max(edge.range[1]) - hit.at)
                };
                let owner = pieces
                    .iter()
                    .copied()
                    .max_by(|x, y| inside(x.1).total_cmp(&inside(y.1)))
                    .filter(|(_, edge)| inside(edge) > 0.0);
                let Some((index, _)) = owner else {
                    return Err(refuse(
                        "boolean.tolerant-seam",
                        "a classified crossing is on no piece of its rim",
                    ));
                };
                // A vertex this near a chart vertex of the rim would be a
                // second vertex inside the first one's tolerance (rule T5).
                let near = pieces.iter().flat_map(|(_, edge)| edge.ends).any(|end| {
                    distance(operands[a].vertices[end], hit.point) <= 4.0 * settings.floor
                });
                if near {
                    return Err(refuse(
                        "boolean.tolerant-seam",
                        format!(
                            "edge {} is crossed within tolerance of a chart vertex, without being crossed at it",
                            hit.origin
                        ),
                    ));
                }
                (index, hit.at, vertices.add(hit.point))
            }
        };
        let mut face = None;
        for &chart in operands[b].charts(hit.face) {
            if operands[b].place(chart, hit.point, CHART_JOIN, &settings.tolerance, dec)?
                == Place::Inside
            {
                face = Some(chart);
                break;
            }
        }
        let face = face.ok_or_else(|| {
            refuse(
                "boolean.tolerant-seam",
                "a classified crossing has no face chart",
            )
        })?;
        let chart = operands[b].chart_edge(face, hit.point, CHART_JOIN);
        found.push(Crossing {
            side: hit.side,
            edge,
            at,
            vertex,
            chart,
        });
    }
    Ok(found)
}

/// Where the tool's seams must not be: what [`Sections`] holds, from the rim
/// crossings and the traced curves.
pub(super) fn sections(
    tool: &Operand,
    crossings: &[PhysicalCrossing],
    traces: &[PhysicalTrace],
) -> Sections {
    Sections {
        ends: crossings
            .iter()
            .filter(|hit| hit.branches.is_none())
            .map(|hit| hit.point)
            .collect(),
        branches: crossings
            .iter()
            .filter(|hit| hit.side == Side::Tool)
            .filter_map(|hit| hit.branches)
            .collect(),
        curves: traces
            .iter()
            .filter(|trace| {
                !matches!(
                    tool.surface_of(trace.faces[1]),
                    Some(Implicit::Plane { .. })
                )
            })
            .map(|trace| trace.points.clone())
            .collect(),
    }
}

/// The point several surfaces share next to `start`, by Gauss-Newton steps
/// of least length on their signed distances. Two of the surfaces may touch
/// along the edge they share, as a rolled face touches the face it rolls
/// off: the step is then the least one that brings the point onto all of
/// them. `None` where the surfaces do not come together within `reach`.
fn meeting_point(surfaces: &[&Implicit], start: V, reach: f64) -> Option<V> {
    let mut p = start;
    for _ in 0..24 {
        let mut rows = Vec::with_capacity(surfaces.len());
        let mut worst = 0.0f64;
        for surface in surfaces {
            let value = surface.signed(p);
            worst = worst.max(value.abs());
            rows.push((surface.gradient(p)?, value));
        }
        if worst < 1e-13 {
            break;
        }
        // The least step with every row's residual gone, in the least
        // squares sense where rows repeat: the normal equations of the
        // rows' Gram matrix, with a small weight on its diagonal.
        let count = rows.len();
        let mut gram = vec![vec![0.0; count]; count];
        for i in 0..count {
            for j in 0..count {
                gram[i][j] = dot(rows[i].0, rows[j].0) + if i == j { 1e-9 } else { 0.0 };
            }
        }
        let mut weights: Vec<f64> = rows.iter().map(|row| row.1).collect();
        // Gaussian elimination with partial pivoting on a matrix of at
        // most three rows.
        for column in 0..count {
            let pivot = (column..count)
                .max_by(|a, b| gram[*a][column].abs().total_cmp(&gram[*b][column].abs()))?;
            gram.swap(column, pivot);
            weights.swap(column, pivot);
            if gram[column][column].abs() < 1e-300 {
                return None;
            }
            for row in column + 1..count {
                let factor = gram[row][column] / gram[column][column];
                for k in column..count {
                    gram[row][k] -= factor * gram[column][k];
                }
                weights[row] -= factor * weights[column];
            }
        }
        for column in (0..count).rev() {
            for k in column + 1..count {
                weights[column] -= gram[column][k] * weights[k];
            }
            weights[column] /= gram[column][column];
        }
        for (row, weight) in rows.iter().zip(&weights) {
            p = sub(p, mul(row.0, *weight));
        }
    }
    let on_all = surfaces
        .iter()
        .all(|surface| surface.signed(p).abs() < 1e-10);
    (on_all && distance(p, start) <= reach).then_some(p)
}

/// The point of two surfaces nearest `p` along their normals, by Newton's
/// method on the two signed distances.
fn onto(first: &Implicit, second: &Implicit, mut p: V) -> Option<V> {
    let mut worst = f64::INFINITY;
    for _ in 0..48 {
        let (a, b) = (first.signed(p), second.signed(p));
        worst = a.abs().max(b.abs());
        if worst < 1e-13 {
            return Some(p);
        }
        let (n, m) = (first.gradient(p)?, second.gradient(p)?);
        let together = dot(n, m);
        let spread = 1.0 - together * together;
        if spread < FLATTEST * FLATTEST {
            return None;
        }
        let x = (a - together * b) / spread;
        let y = (b - together * a) / spread;
        p = sub(p, add(mul(n, x), mul(m, y)));
    }
    (worst < 1e-10).then_some(p)
}

/// The unit direction of the curve two surfaces share at a point of both.
fn along(first: &Implicit, second: &Implicit, p: V) -> Option<V> {
    let direction = cross(first.gradient(p)?, second.gradient(p)?);
    (norm(direction) >= FLATTEST)
        .then(|| unit(direction))
        .flatten()
}

/// The points of a walk along the curve two surfaces share, from one end to
/// the end it arrives at.
struct Walk {
    points: Vec<V>,
    arrived: usize,
}

fn straight_carriers(first: &Implicit, second: &Implicit) -> bool {
    let angular_error = 32.0 * f64::EPSILON;
    match (first, second) {
        (Implicit::Plane { .. }, Implicit::Plane { .. }) => true,
        (Implicit::Plane { normal, .. }, Implicit::Cylinder { axis, .. })
        | (Implicit::Cylinder { axis, .. }, Implicit::Plane { normal, .. }) => {
            dot(*normal, *axis).abs() <= angular_error
        }
        (Implicit::Cylinder { axis: a, .. }, Implicit::Cylinder { axis: b, .. }) => {
            norm(cross(*a, *b)) <= angular_error
        }
        _ => false,
    }
}

/// Walks the shared curve of two surfaces from `start` until it comes to
/// another unused end that it enters against that end's own direction.
fn walk(
    first: &Implicit,
    second: &Implicit,
    ends: &[End],
    start: usize,
    closed: bool,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<Walk, Refusal> {
    let reach = settings.size;
    let crossing_reach = if closed { 0.0 } else { settings.reach };
    let lost = |why: &str| refuse("boolean.tolerant-section", why.to_owned());
    let mut p = onto(first, second, ends[start].point)
        .ok_or_else(|| lost("a crossing is not on the curve its two faces share"))?;
    let mut heading =
        along(first, second, p).ok_or_else(|| lost("two faces touch along their shared curve"))?;
    if dot(heading, ends[start].inward) < 0.0 {
        heading = mul(heading, -1.0);
    }
    if !closed && straight_carriers(first, second) {
        let mut arrival = None;
        for (index, end) in ends.iter().enumerate() {
            dec.charge_work(1)?;
            if end.used || index == start {
                continue;
            }
            let Some(foot) = onto(first, second, end.point) else {
                continue;
            };
            let delta = sub(foot, p);
            let ahead = dot(delta, heading);
            if ahead > 0.0
                && norm(cross(delta, heading)) <= CHART_JOIN
                && distance(foot, end.point) <= settings.reach
                && arrival.is_none_or(|(closest, _, _)| ahead < closest)
            {
                arrival = Some((ahead, index, foot));
            }
        }
        if let Some((_, index, foot)) = arrival {
            if dot(heading, ends[index].inward) >= 0.0 {
                return Err(lost(
                    "a shared curve arrives at a crossing from the side it should leave it on",
                ));
            }
            return Ok(Walk {
                points: vec![p, foot],
                arrived: index,
            });
        }
    }
    // A step turns the curve by a tenth of a radian at most, so it starts
    // at a sixteenth of the tighter surface's radius.
    let widest = match (first.radius(), second.radius()) {
        (Some(a), Some(b)) => a.min(b) / 4.0,
        (Some(a), None) | (None, Some(a)) => a / 4.0,
        (None, None) => reach,
    };
    let mut step = widest / 4.0;
    let mut points = vec![p];
    let mut travelled = 0.0;
    for _ in 0..200_000 {
        dec.charge_work(1)?;
        // An apex the next step would come to or pass. The curve that leaves
        // it straight against the walk is the one the walk is on.
        let apex = ends
            .iter()
            .enumerate()
            .filter(|(index, end)| end.apex && !end.used && *index != start)
            .filter_map(|(index, end)| {
                let from = sub(end.point, p);
                let ahead = dot(from, heading);
                let against = dot(heading, end.inward);
                (against < 0.0
                    && (0.0..=step).contains(&ahead)
                    && norm(cross(from, heading)) <= 0.1 * ahead + settings.reach)
                    .then_some((against, index))
            })
            .min_by(|a, b| a.0.total_cmp(&b.0));
        if let Some((_, index)) = apex {
            points.push(ends[index].point);
            return Ok(Walk {
                points,
                arrived: index,
            });
        }
        let Some(next) = onto(first, second, add(p, mul(heading, step))) else {
            step *= 0.5;
            if step < 1e-9 {
                return Err(lost("a walk along a shared curve stopped"));
            }
            continue;
        };
        let Some(mut direction) = along(first, second, next) else {
            return Err(lost("two faces touch along their shared curve"));
        };
        if dot(direction, heading) < 0.0 {
            direction = mul(direction, -1.0);
        }
        let turn = dot(direction, heading);
        if turn < 0.995 && step > 1e-6 {
            step *= 0.5;
            continue;
        }
        // An end between here and the next point, within reach of the
        // curve, that the walk enters against the end's own direction.
        let chord = sub(next, p);
        let length = norm(chord);
        let mut arrival = None;
        for (index, end) in ends.iter().enumerate() {
            if end.used || index == start || (closed && points.len() < 4) {
                continue;
            }
            let ahead = dot(sub(end.point, p), chord) / (length * length);
            if !(0.0..=1.0).contains(&ahead) {
                continue;
            }
            let Some(foot) = onto(first, second, end.point) else {
                continue;
            };
            // The foot of the end on the curve lies between the two points
            // along the chord, and no farther off it than the curve bends.
            let off = distance(foot, lerp(p, next, ahead));
            if off > 0.25 * length + crossing_reach {
                continue;
            }
            if distance(foot, end.point) > settings.reach {
                continue;
            }
            if arrival.is_none_or(|(closest, _, _)| ahead < closest) {
                arrival = Some((ahead, index, foot));
            }
        }
        if let Some((_, index, foot)) = arrival {
            if dot(direction, ends[index].inward) >= 0.0 {
                return Err(lost(
                    "a shared curve arrives at a crossing from the side it should leave it on",
                ));
            }
            points.push(foot);
            return Ok(Walk {
                points,
                arrived: index,
            });
        }
        travelled += length;
        if travelled > 64.0 * reach {
            return Err(lost("a shared curve leaves the two bodies without an end"));
        }
        points.push(next);
        p = next;
        heading = direction;
        if turn > 0.9995 {
            step = (step * 1.5).min(widest);
        }
    }
    Err(lost("a shared curve has no end within the step limit"))
}

/// A walk with points of the shared curve put in between its own until it
/// has at least nine, so that a short walk of two or three steps shows its
/// shape.
fn filled(first: &Implicit, second: &Implicit, mut points: Vec<V>) -> Option<Vec<V>> {
    while points.len() < 9 {
        let mut next = Vec::with_capacity(2 * points.len());
        for pair in points.windows(2) {
            next.push(pair[0]);
            next.push(onto(first, second, lerp(pair[0], pair[1], 0.5))?);
        }
        next.push(points[points.len() - 1]);
        points = next;
    }
    Some(points)
}

/// Whether the points of a walk lie on one straight line.
fn straight(points: &[V]) -> bool {
    let (first, last) = (points[0], points[points.len() - 1]);
    let Some(direction) = unit(sub(last, first)) else {
        return false;
    };
    let length = distance(first, last);
    points.iter().all(|p| {
        let from = sub(*p, first);
        norm(sub(from, mul(direction, dot(from, direction)))) <= 1e-10 * length.max(1.0)
    })
}

/// The circle the points of a walk lie on, as its centre, its unit normal
/// with the walk turning counter-clockwise round it, and its radius.
fn circular(points: &[V]) -> Option<(V, V, f64)> {
    if points.len() < 5 {
        return None;
    }
    let (a, b, c) = (
        points[0],
        points[points.len() / 3],
        points[2 * points.len() / 3],
    );
    // The centre of the circle through three points (Weisstein, "Circumcircle").
    let (ab, ac) = (sub(b, a), sub(c, a));
    let normal = cross(ab, ac);
    let size = dot(normal, normal);
    if size < 1e-18 {
        return None;
    }
    let offset = mul(
        add(
            mul(cross(normal, ab), dot(ac, ac)),
            mul(cross(ac, normal), dot(ab, ab)),
        ),
        1.0 / (2.0 * size),
    );
    let centre = add(a, offset);
    let radius = norm(offset);
    let mut normal = unit(normal)?;
    if dot(cross(sub(a, centre), sub(points[1], a)), normal) < 0.0 {
        normal = mul(normal, -1.0);
    }
    let fits = points.iter().all(|p| {
        let from = sub(*p, centre);
        (norm(from) - radius).abs() <= 1e-10 * radius.max(1.0)
            && dot(from, normal).abs() <= 1e-10 * radius.max(1.0)
    });
    fits.then_some((centre, normal, radius))
}

fn rational(value: f64) -> Result<Rational, Refusal> {
    Rational::from_f64_exact(value)
        .ok_or_else(|| refuse("boolean.tolerant-range", "a coordinate is not finite"))
}

/// The straight segment between two vertices: the line through both, over
/// zero to one.
fn line(vertices: &Vertices, from: usize, to: usize) -> Segment {
    let (a, b) = (vertices.position(from), vertices.position(to));
    let [x, y, z] = a.clone();
    let direction: [Rational; 3] = std::array::from_fn(|i| &b[i] - &a[i]);
    Segment {
        curve: Curve::Line(Line {
            origin: Point3::new(x.into(), y.into(), z.into()),
            dir: real_vector(direction),
        }),
        parameters: Some([Rational::zero(), Rational::one()]),
        samples: vec![vertices.points[from], vertices.points[to]],
    }
}

/// The pieces a walk is cut into, as the index of each cut in the walk,
/// first and last included.
///
/// A piece turns by about half a radian at most in all, so it is evenly
/// curved and a few spans fit it: a piece with a tight turn at one end of a
/// long gentle stretch would need hundreds. It also runs one way along the
/// line between its own two ends, so the distance along the line reads it.
/// The pieces share the walk's turning evenly. Cut wherever half a radian was
/// full, a walk could end in a piece of any length, down to nothing.
fn one_way(points: &[V]) -> Vec<usize> {
    let mut turned = vec![0.0; points.len()];
    for at in 1..points.len() - 1 {
        let steps =
            unit(sub(points[at], points[at - 1])).zip(unit(sub(points[at + 1], points[at])));
        turned[at] = turned[at - 1]
            + steps.map_or(0.0, |(before, after)| {
                libm::acos(dot(before, after).clamp(-1.0, 1.0))
            });
    }
    let last = points.len() - 1;
    let total = turned[last - 1];
    let pieces = (total / 0.5).ceil().max(1.0);
    let mut cuts = vec![0];
    for at in 1..last {
        if turned[at] >= total * cuts.len() as f64 / pieces && (cuts.len() as f64) < pieces {
            cuts.push(at);
        }
    }
    cuts.push(last);
    cuts
}

/// Samples a curve over 0..1, given with its derivative, for a C2 quintic:
/// position, first and second derivative at the ends of uniform spans.
/// Spans are halved until the quintic is within `bound` of the curve at the
/// middle of every span, where a quintic through exact ends, slopes and
/// curvatures is furthest off.
///
/// This is the sampling of the native rolling-ball junctions with two
/// differences. The second derivative is a fourth-order difference of the
/// first over a quarter of a span, so it sharpens as the spans do; a
/// junction's is taken over a fixed wide step, because a junction curve
/// starts where its two surfaces touch, and a shared curve of two faces that
/// cross does not. And the bound is the caller's.
fn sampled<F: FnMut(f64) -> Option<(V, V)>>(mut f: F, bound: f64) -> Option<Samples> {
    const MOST: usize = 1024;
    let mut spans = 4;
    loop {
        let width = 1.0 / spans as f64;
        let h = width / 4.0;
        let one_sided = |f: &mut F, s: f64, here: V, direction: f64| -> Option<V> {
            let mut sum = mul(here, -25.0);
            for (k, weight) in [48.0, -36.0, 16.0, -3.0].into_iter().enumerate() {
                sum = add(sum, mul(f(s + direction * h * (k + 1) as f64)?.1, weight));
            }
            Some(mul(sum, direction / (12.0 * h)))
        };
        let mut points = Vec::with_capacity(spans + 1);
        let mut slopes = Vec::with_capacity(spans + 1);
        let mut bends = Vec::with_capacity(spans + 1);
        for i in 0..=spans {
            let s = i as f64 * width;
            let (point, slope) = f(s)?;
            bends.push(if i == 0 {
                one_sided(&mut f, s, slope, 1.0)?
            } else if i == spans {
                one_sided(&mut f, s, slope, -1.0)?
            } else {
                let outer = sub(f(s - 2.0 * h)?.1, f(s + 2.0 * h)?.1);
                let inner = sub(f(s + h)?.1, f(s - h)?.1);
                mul(add(outer, mul(inner, 8.0)), 1.0 / (12.0 * h))
            });
            points.push(point);
            slopes.push(slope);
        }
        let mut worst = 0.0f64;
        for i in 0..spans {
            let middle = add(
                add(
                    mul(add(points[i], points[i + 1]), 0.5),
                    mul(sub(slopes[i], slopes[i + 1]), 5.0 * width / 32.0),
                ),
                mul(add(bends[i], bends[i + 1]), width * width / 64.0),
            );
            worst = worst.max(distance(middle, f((i as f64 + 0.5) * width)?.0));
        }
        if worst < bound {
            return Some((points, slopes, bends));
        }
        if spans >= MOST || !worst.is_finite() {
            return None;
        }
        spans *= 2;
    }
}

/// The same curve over 0..1 by its share of arc length, at one speed, so
/// the uniform samples the embedding takes of the fitted curve land evenly
/// along it however fast the curve's own parameter runs.
///
/// This is the reparametrisation of the native rolling-ball junctions with
/// one difference in how a length is read. A junction curve is a closed
/// form, and its three-point Gauss-Legendre lengths settle to rounding. A
/// shared curve is read by Newton's method and carries its rounding, so a
/// length here is the five-point rule's, the three-point rule beside it
/// says when a piece is short enough, and the halving stops at a part in a
/// thousand million or twenty times. The five-point rule on such a piece is
/// good to rounding, so the share of length runs smoothly along the curve.
fn by_length<F: FnMut(f64) -> Option<(V, V)>>(
    mut f: F,
) -> Option<impl FnMut(f64) -> Option<(V, V)>> {
    // Gauss-Legendre lengths of the piece from `a` to `b`: the five-point
    // rule and the three-point one (Abramowitz and Stegun, table 25.4).
    fn piece(f: &mut impl FnMut(f64) -> Option<(V, V)>, a: f64, b: f64) -> Option<(f64, f64)> {
        let (middle, half) = (0.5 * (a + b), 0.5 * (b - a));
        let mut speed = |offset: f64| f(middle + half * offset).map(|(_, slope)| norm(slope));
        let centre = speed(0.0)?;
        let five = 0.568_888_888_888_888_9 * centre
            + 0.478_628_670_499_366_5
                * (speed(-0.538_469_310_105_683_1)? + speed(0.538_469_310_105_683_1)?)
            + 0.236_926_885_056_189_1
                * (speed(-0.906_179_845_938_664)? + speed(0.906_179_845_938_664)?);
        let offset = 0.6f64.sqrt();
        let three = (5.0 * (speed(-offset)? + speed(offset)?) + 8.0 * centre) / 9.0;
        Some((half * five, half * three))
    }
    const PANELS: usize = 8;
    const DEPTH: usize = 20;
    let mut pending: Vec<(f64, f64, usize)> = Vec::new();
    for i in (0..PANELS).rev() {
        pending.push((i as f64 / PANELS as f64, (i + 1) as f64 / PANELS as f64, 0));
    }
    // The start of each piece and the length before it, with the end last.
    let mut table = vec![(0.0, 0.0)];
    let mut total = 0.0;
    while let Some((a, b, depth)) = pending.pop() {
        let (five, three) = piece(&mut f, a, b)?;
        if !five.is_finite() {
            return None;
        }
        if (five - three).abs() <= 1e-9 * five || depth >= DEPTH {
            total += five;
            table.push((b, total));
        } else {
            let middle = 0.5 * (a + b);
            pending.push((middle, b, depth + 1));
            pending.push((a, middle, depth + 1));
        }
    }
    if total.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    Some(move |share: f64| -> Option<(V, V)> {
        let scaled = |f: &mut F, s: f64| -> Option<(V, V)> {
            f(s).map(|(point, slope)| (point, mul(slope, total / norm(slope))))
        };
        if share <= 0.0 {
            return scaled(&mut f, 0.0);
        }
        if share >= 1.0 {
            return scaled(&mut f, 1.0);
        }
        let target = share * total;
        let after = table
            .partition_point(|(_, before)| *before <= target)
            .clamp(1, table.len() - 1);
        let ((a, before), (b, _)) = (table[after - 1], table[after]);
        // Newton on the length from the piece's start, kept inside the piece.
        let mut s = 0.5 * (a + b);
        for _ in 0..16 {
            let speed = norm(f(s)?.1);
            let step = (piece(&mut f, a, s)?.0 - (target - before)) / speed;
            s = (s - step).clamp(a, b);
            if step.abs() <= 1e-15 {
                break;
            }
        }
        scaled(&mut f, s)
    })
}

/// The fitted segment through the points of one piece of a walk, with its
/// two ends at the given positions.
///
/// The curve is read over the distance along the line between the piece's
/// ends: at each distance, the point of both surfaces in the plane square
/// to that line. The fit is the C2 quintic of the native rolling-ball
/// junctions, over the share of the piece's length, to `bound`.
fn fitted(
    first: &Implicit,
    second: &Implicit,
    points: &[V],
    ends: [V; 2],
    bound: f64,
    dec: &mut Decider,
) -> Result<Segment, Refusal> {
    let failed = || {
        refuse(
            "boolean.tolerant-fit",
            "a curve two faces share has no fit within its bound",
        )
    };
    let (start, finish) = (points[0], points[points.len() - 1]);
    let direction = unit(sub(finish, start)).ok_or_else(failed)?;
    let length = distance(start, finish);
    let stations: Vec<f64> = points
        .iter()
        .map(|p| dot(sub(*p, start), direction))
        .collect();
    let curve = |share: f64| -> Option<(V, V)> {
        let target = share.clamp(0.0, 1.0) * length;
        let after = stations
            .partition_point(|station| *station <= target)
            .clamp(1, stations.len() - 1);
        let width = stations[after] - stations[after - 1];
        let mut p = lerp(
            points[after - 1],
            points[after],
            if width > 0.0 {
                (target - stations[after - 1]) / width
            } else {
                0.0
            },
        );
        // Newton on the two signed distances and the station, until a
        // step moves the point by no more than its rounding.
        for _ in 0..48 {
            let (n, m) = (first.gradient(p)?, second.gradient(p)?);
            let residual = [
                first.signed(p),
                second.signed(p),
                dot(sub(p, start), direction) - target,
            ];
            // Cramer's rule on the three rows.
            let determinant = dot(n, cross(m, direction));
            if determinant.abs() < 1e-9 {
                return None;
            }
            let shift = mul(
                add(
                    add(
                        mul(cross(m, direction), residual[0]),
                        mul(cross(direction, n), residual[1]),
                    ),
                    mul(cross(n, m), residual[2]),
                ),
                1.0 / determinant,
            );
            p = sub(p, shift);
            if norm(shift) <= 4.0 * f64::EPSILON * (1.0 + norm(p)) {
                break;
            }
        }
        let mut tangent = unit(cross(first.gradient(p)?, second.gradient(p)?))?;
        let run = dot(tangent, direction);
        if run < 0.0 {
            tangent = mul(tangent, -1.0);
        }
        if run.abs() < 0.25 {
            return None;
        }
        Some((p, mul(tangent, length / run.abs())))
    };
    let mut refusal = None;
    let metered = |share| {
        if let Err(error) = dec.charge_traversal(1) {
            refusal = Some(error);
            return None;
        }
        curve(share)
    };
    let samples = by_length(metered).and_then(|even| sampled(even, bound));
    if let Some(error) = refusal {
        return Err(error);
    }
    let mut samples = samples.ok_or_else(failed)?;
    samples.0[0] = ends[0];
    *samples.0.last_mut().expect("sampled curve") = ends[1];
    let fit = quintic(&samples, dec)?;
    let mut shown = Vec::with_capacity(points.len());
    shown.push(ends[0]);
    shown.extend_from_slice(&points[1..points.len() - 1]);
    shown.push(ends[1]);
    Ok(Segment {
        curve: Curve::BSpline(fit),
        parameters: Some([Rational::zero(), Rational::one()]),
        samples: shown,
    })
}

/// The chain of vertices and the segments of a shared curve through the
/// points of a walk, from one vertex to another: a line, arcs of a circle,
/// or fitted pieces with a new vertex between each two.
///
/// A curve that ends at the vertex it starts from is closed. A closed
/// circle is two arcs, so that no edge of the result is a whole ring.
#[allow(clippy::too_many_arguments)]
fn shaped(
    first: &Implicit,
    second: &Implicit,
    points: &[V],
    [from, to]: [usize; 2],
    bound: f64,
    vertices: &mut Vertices,
    dec: &mut Decider,
) -> Result<(Vec<usize>, Vec<Segment>), Refusal> {
    let mut chain = vec![from];
    let mut segments = Vec::new();
    if straight(points) && from != to {
        segments.push(line(vertices, from, to));
    } else if let Some((centre, normal, radius)) = circular(points)
        // A section on a fitted carrier is no exact circle, however close
        // its points come to one.
        .filter(|_| {
            ![first, second]
                .into_iter()
                .any(|surface| matches!(surface, Implicit::Local(_) | Implicit::Patch(_)))
        })
    {
        let axis = exact_vector(normal)?;
        let reference = perpendicular(&axis, sub(points[0], centre))?;
        let [x, y, z] = [centre[0], centre[1], centre[2]].map(rational);
        // The squared radius is the square of a rational, so the radius
        // the STEP writer asks for is one.
        let radius = rational(radius)?;
        let circle = Circle {
            center: Point3::new(x?.into(), y?.into(), z?.into()),
            normal: real_vector(axis),
            radius_sq: Real::from_rational(&radius * &radius),
            ref_dir: reference,
        };
        if from == to {
            // The point of the walk farthest from its start halves it.
            let half = (0..points.len())
                .max_by(|a, b| {
                    distance(points[*a], points[0]).total_cmp(&distance(points[*b], points[0]))
                })
                .expect("a walk has points");
            chain.push(vertices.add(points[half]));
            for samples in [&points[..=half], &points[half..]] {
                segments.push(Segment {
                    curve: Curve::Circle(circle.clone()),
                    parameters: None,
                    samples: samples.to_vec(),
                });
            }
        } else {
            segments.push(Segment {
                curve: Curve::Circle(circle),
                parameters: None,
                samples: points.to_vec(),
            });
        }
    } else {
        let cuts = one_way(points);
        for pair in cuts.windows(2) {
            let piece = &points[pair[0]..=pair[1]];
            let start_point = if pair[0] == 0 {
                vertices.points[from]
            } else {
                piece[0]
            };
            let end_point = if pair[1] + 1 == points.len() {
                vertices.points[to]
            } else {
                piece[piece.len() - 1]
            };
            segments.push(fitted(
                first,
                second,
                piece,
                [start_point, end_point],
                bound,
                dec,
            )?);
            if pair[1] + 1 != points.len() {
                chain.push(vertices.add(end_point));
            }
        }
    }
    chain.push(to);
    Ok((chain, segments))
}

/// A trace with points put in where it turns quickly round a face's axis, so
/// that no step goes far round it: a curve that passes close to the point of a
/// cone goes half way round in no distance at all.
fn steady(
    first: &Implicit,
    second: &Implicit,
    points: Vec<V>,
    sheets: &[super::operand::Sheet<'_>],
    dec: &mut Decider,
) -> Result<Vec<V>, Refusal> {
    // At an apex the angle has no value, and nothing goes round.
    let apexes: Vec<V> = [first, second]
        .into_iter()
        .filter_map(|surface| match surface {
            Implicit::Cone { apex, .. } => Some(*apex),
            _ => None,
        })
        .collect();
    let far = |a: V, b: V| {
        if apexes
            .iter()
            .any(|apex| distance(*apex, a) <= CHART_JOIN || distance(*apex, b) <= CHART_JOIN)
        {
            return false;
        }
        sheets.iter().any(|sheet| {
            let (Some(a), Some(b)) = (sheet.parameters(a), sheet.parameters(b)) else {
                return false;
            };
            let turn = std::f64::consts::TAU;
            let step = a[0] - b[0];
            (step - (step / turn).round() * turn).abs() > 0.6
        })
    };
    let mut made = Vec::with_capacity(points.len());
    for pair in points.windows(2) {
        dec.charge_work(1)?;
        made.push(pair[0]);
        let mut pending = vec![(pair[0], pair[1], 0u32)];
        while let Some((a, b, depth)) = pending.pop() {
            if depth < 24
                && far(a, b)
                && let Some(middle) = onto(first, second, lerp(a, b, 0.5))
                && distance(middle, a) > 1e-9
                && distance(middle, b) > 1e-9
            {
                pending.push((middle, b, depth + 1));
                pending.push((a, middle, depth + 1));
                continue;
            }
            made.push(b);
        }
        made.pop();
    }
    made.extend(points.last());
    Ok(made)
}

fn off_trace(points: &[V], p: V) -> f64 {
    points.windows(2).fold(f64::INFINITY, |least, pair| {
        let along = sub(pair[1], pair[0]);
        let length = dot(along, along);
        let share = if length > 0.0 {
            (dot(sub(p, pair[0]), along) / length).clamp(0.0, 1.0)
        } else {
            0.0
        };
        least.min(distance(p, lerp(pair[0], pair[1], share)))
    })
}

/// Points of the curve two surfaces share between two of its points,
/// stepped along the chord and put on both surfaces. `None` where a point
/// has no place on both, or the steps do not move steadily from one end to
/// the other.
fn marched(
    first: &Implicit,
    second: &Implicit,
    from: V,
    to: V,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<Option<Vec<V>>, Refusal> {
    let length = distance(from, to);
    let pieces = (length / (0.02 * first.radius().unwrap_or(1.0).min(1.0)))
        .ceil()
        .clamp(16.0, 4096.0) as usize;
    dec.charge_work(pieces as u64)?;
    let mut points = vec![from];
    for k in 1..pieces {
        let guess = lerp(from, to, k as f64 / pieces as f64);
        let Some(p) = onto(first, second, guess) else {
            return Ok(None);
        };
        let last = points[points.len() - 1];
        if distance(p, last) > 4.0 * length / pieces as f64 + settings.floor
            || dot(sub(p, last), sub(to, from)) <= 0.0
        {
            return Ok(None);
        }
        points.push(p);
    }
    points.push(to);
    Ok(Some(points))
}

/// A curve two faces share, traced on the physical faces before either is
/// cut into charts.
pub(super) struct PhysicalTrace {
    /// The target's face and the tool's face.
    pub faces: [usize; 2],
    points: Vec<V>,
    /// The rim crossings at its two ends, by their places among the
    /// crossings. `None` for a closed curve, which crosses no rim.
    ends: Option<[usize; 2]>,
    /// How far off each surface the curve was traced, along its normal: an
    /// apex at an end of it is that far from the surface.
    pub shift: [f64; 2],
}

/// Whether two faces can share a closed curve that crosses no edge of
/// either.
///
/// Two planes share a line. A plane meets a cylinder in lines or in one
/// curve that goes round the cylinder, and that curve is inside the
/// cylinder's face only where the face goes all the way round.
fn may_close(operands: [&Operand; 2], faces: [usize; 2], surfaces: [&Implicit; 2]) -> bool {
    match surfaces {
        [Implicit::Plane { .. }, Implicit::Plane { .. }] => false,
        [Implicit::Plane { .. }, Implicit::Cylinder { .. }] => operands[1].goes_round(faces[1]),
        [Implicit::Cylinder { .. }, Implicit::Plane { .. }] => operands[0].goes_round(faces[0]),
        _ => true,
    }
}

/// The direction a shared curve leaves a rim crossing in, into the rim's
/// own face.
fn section_inward(
    operand: &Operand,
    face: usize,
    edge: usize,
    at: f64,
    point: V,
    first: &Implicit,
    second: &Implicit,
) -> Option<V> {
    let shared = along(first, second, point)?;
    let into = operand.inward(face, edge, point, at)?;
    let side = dot(shared, into);
    if side.abs() < FLATTEST * norm(into) {
        return None;
    }
    Some(if side > 0.0 {
        shared
    } else {
        mul(shared, -1.0)
    })
}

/// The curves the two bodies' physical faces share, each from one rim
/// crossing to another. Every pair of faces is traced here, whatever its
/// surfaces are.
pub(super) fn physical_traces(
    operands: [&Operand; 2],
    crossings: &[PhysicalCrossing],
    certified: &Certified,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<Vec<PhysicalTrace>, Refusal> {
    let mut pairs = BTreeMap::<[usize; 2], Vec<End>>::new();
    for (index, hit) in crossings.iter().enumerate() {
        let (own, other) = (
            operands[hit.side as usize],
            operands[hit.side.other() as usize],
        );
        let edge = &own.edges[hit.edge];
        let second = other
            .surface_of(hit.face)
            .expect("a classified crossing has a surface");
        if let Some(branches) = hit.branches {
            let mut faces = [own.group_of[edge.uses[0].0]; 2];
            faces[hit.side.other() as usize] = hit.face;
            pairs
                .entry(faces)
                .or_default()
                .extend(branches.map(|inward| End {
                    point: hit.point,
                    inward,
                    used: false,
                    hit: Some(index),
                    apex: true,
                }));
            continue;
        }
        let mut seen = BTreeSet::new();
        for &(chart, ..) in &edge.uses {
            dec.charge_work(1)?;
            let face = own.group_of[chart];
            if !seen.insert(face) {
                continue;
            }
            let first = own
                .surface_of(face)
                .ok_or_else(|| fitted_face(&own.faces[face]))?;
            let inward = section_inward(own, chart, hit.edge, hit.at, hit.point, first, second)
                .ok_or_else(|| {
                    refuse(
                        "boolean.tolerant-contact",
                        format!(
                            "faces {} and {} touch where edge {} goes through",
                            own.faces[face].key, other.faces[hit.face].key, edge.key
                        ),
                    )
                })?;
            let mut faces = [face; 2];
            faces[hit.side.other() as usize] = hit.face;
            pairs.entry(faces).or_default().push(End {
                point: hit.point,
                inward,
                used: false,
                hit: Some(index),
                apex: false,
            });
        }
    }
    let mut traces = Vec::new();
    for (faces, mut ends) in pairs {
        // A walk can arrive at an apex but not start from one.
        ends.sort_by_key(|end| end.apex);
        // An apex is in the other face within its tolerance. The curves are
        // those of the surface through the apex, which is that far from it.
        let surfaces = [0, 1].map(|i| operands[i].surface_of(faces[i]).unwrap());
        let shift = surfaces.map(|surface| {
            ends.last()
                .filter(|end| end.apex)
                .map_or(0.0, |end| surface.signed(end.point))
        });
        dec.charge_work(ends.len() as u64)?;
        let moved = [0, 1].map(|i| surfaces[i].offset(shift[i]));
        let [first, second] = &moved;
        if ends.len() % 2 != 0 {
            return Err(refuse(
                "boolean.tolerant-section",
                format!(
                    "the crossings of faces {} and {} do not pair into shared curves",
                    operands[0].faces[faces[0]].key, operands[1].faces[faces[1]].key
                ),
            ));
        }
        // A certified face's open piece is stepped between its two ends on
        // the local reading; its record says those ends are one piece.
        if certified.faces.contains(&faces[0]) {
            let names = || {
                format!(
                    "{} and {}",
                    operands[0].faces[faces[0]].key, operands[1].faces[faces[1]].key
                )
            };
            let [Some(a), Some(b)] = [0, 1].map(|i| ends.get(i).and_then(|end| end.hit)) else {
                return Err(refuse(
                    "boolean.tolerant-section",
                    format!("faces {} have a section end with no crossing", names()),
                ));
            };
            if ends.len() != 2 {
                return Err(refuse(
                    "boolean.tolerant-section",
                    format!(
                        "faces {} have {} section ends; pairing more than two needs the certified components",
                        names(),
                        ends.len()
                    ),
                ));
            }
            let points = marched(first, second, ends[0].point, ends[1].point, settings, dec)?
                .ok_or_else(|| {
                    refuse(
                        "boolean.tolerant-section",
                        format!(
                            "the certified piece of faces {} has no stepped reading",
                            names()
                        ),
                    )
                })?;
            traces.push(PhysicalTrace {
                faces,
                points,
                ends: Some([a, b]),
                shift,
            });
            continue;
        }
        for start in 0..ends.len() {
            if ends[start].used {
                continue;
            }
            ends[start].used = true;
            let walked = walk(first, second, &ends, start, false, settings, dec)?;
            ends[walked.arrived].used = true;
            let hits = [start, walked.arrived].map(|end| ends[end].hit.expect("a rim crossing"));
            traces.push(PhysicalTrace {
                faces,
                points: walked.points,
                ends: Some(hits),
                shift,
            });
        }
    }
    // Each certified face meets each tool face in as many open pieces as its
    // clipped record holds: a missed or extra piece is not guessed at.
    for (pair, count) in &certified.arcs {
        let made = traces.iter().filter(|trace| trace.faces == *pair).count();
        if made != *count {
            return Err(refuse(
                "boolean.tolerant-section",
                format!(
                    "faces {} and {} have {made} stepped pieces against {count} certified arcs",
                    operands[0].faces[pair[0]].key, operands[1].faces[pair[1]].key
                ),
            ));
        }
    }
    Ok(traces)
}

/// The whole of the curve two surfaces share through a point, as far as it
/// stays in a box: its points, and whether it comes back to the first one.
/// `None` where it cannot be followed, as at a point where the two touch.
fn component(
    first: &Implicit,
    second: &Implicit,
    start: V,
    [low, high]: [V; 2],
    dec: &mut Decider,
) -> Result<Option<(Vec<V>, bool)>, Refusal> {
    let widest = match (first.radius(), second.radius()) {
        (Some(a), Some(b)) => a.min(b),
        (Some(a), None) | (None, Some(a)) => a,
        (None, None) => distance(low, high),
    } / 4.0;
    let outside = |p: V| (0..3).any(|k| p[k] < low[k] - widest || p[k] > high[k] + widest);
    let Some(leaving) = along(first, second, start) else {
        return Ok(None);
    };
    let mut halves: [Vec<V>; 2] = Default::default();
    for (half, way) in halves.iter_mut().zip([1.0, -1.0]) {
        let mut p = start;
        let mut heading = mul(leaving, way);
        let mut step = widest / 4.0;
        half.push(p);
        loop {
            dec.charge_work(1)?;
            if half.len() > 20_000 {
                return Ok(None);
            }
            let next = onto(first, second, add(p, mul(heading, step)));
            let turned = next.and_then(|next| {
                let direction = along(first, second, next)?;
                let direction = if dot(direction, heading) < 0.0 {
                    mul(direction, -1.0)
                } else {
                    direction
                };
                Some((next, direction, dot(direction, heading)))
            });
            let Some((next, direction, turn)) = turned.filter(|(.., turn)| *turn >= 0.995) else {
                step *= 0.5;
                if step < 1e-9 {
                    return Ok(None);
                }
                continue;
            };
            let chord = sub(next, p);
            let length = norm(chord);
            let ahead = dot(sub(start, p), chord) / (length * length);
            if half.len() > 3
                && (0.0..=1.0).contains(&ahead)
                && distance(start, lerp(p, next, ahead)) <= 0.25 * length
                && dot(direction, mul(leaving, way)) > 0.9
            {
                half.push(start);
                return Ok(Some((std::mem::take(half), true)));
            }
            half.push(next);
            if outside(next) {
                break;
            }
            p = next;
            heading = direction;
            if turn > 0.9995 {
                step = (step * 1.5).min(widest);
            }
        }
    }
    let [ahead, behind] = halves;
    let mut points: Vec<V> = behind.into_iter().rev().collect();
    points.extend(ahead.into_iter().skip(1));
    Ok(Some((points, false)))
}

/// Points round the one curve a plane and a cylinder share. An empty vector
/// signals that the pair needs a parallelism decision. Other pairs return `None`.
fn ring(first: &Implicit, second: &Implicit) -> Option<Vec<V>> {
    let ((
        Implicit::Plane { origin: at, normal },
        Implicit::Cylinder {
            origin,
            axis,
            radius,
        },
    )
    | (
        Implicit::Cylinder {
            origin,
            axis,
            radius,
        },
        Implicit::Plane { origin: at, normal },
    )) = (first, second)
    else {
        return None;
    };
    const POINTS: usize = 16;
    let steep = dot(*normal, *axis);
    // A direction across the axis, from the coordinate axis that is least
    // along it.
    let least = (0..3)
        .min_by(|a, b| axis[*a].abs().total_cmp(&axis[*b].abs()))
        .expect("three axes");
    let mut reference = [0.0; 3];
    reference[least] = 1.0;
    let Some(u) = unit(cross(*axis, reference)).filter(|_| steep.abs() > FLATTEST * FLATTEST)
    else {
        return Some(Vec::new());
    };
    let v = cross(*axis, u);
    Some(
        (0..POINTS)
            .map(|k| {
                let (sin, cos) = libm::sincos(std::f64::consts::TAU * k as f64 / POINTS as f64);
                let base = add(*origin, add(mul(u, radius * cos), mul(v, radius * sin)));
                add(base, mul(*axis, dot(sub(*at, base), *normal) / steep))
            })
            .collect(),
    )
}

/// The one closed curve a pair of simple surfaces shares, as points round it,
/// or `Some(None)` where the pair shares no closed curve. These are a plane
/// with a cone or a sphere, and two surfaces that turn about one axis. `None`
/// for any other pair, which is searched.
///
/// The search would have to go down to the gap between two surfaces that
/// nearly touch: the tip of a drill just past the face it leaves through, or
/// a countersink on a bore.
#[allow(clippy::option_option)]
fn known_ring(
    first: &Implicit,
    second: &Implicit,
    floor: f64,
    size: f64,
) -> Option<Option<Vec<V>>> {
    const POINTS: usize = 16;
    let round = |axis: V, at: &dyn Fn(V) -> V| -> Option<Vec<V>> {
        let least = (0..3)
            .min_by(|a, b| axis[*a].abs().total_cmp(&axis[*b].abs()))
            .expect("three axes");
        let mut seed = [0.0; 3];
        seed[least] = 1.0;
        let u = unit(cross(axis, seed))?;
        let v = cross(axis, u);
        Some(
            (0..POINTS)
                .map(|k| {
                    let (sin, cos) = libm::sincos(std::f64::consts::TAU * k as f64 / POINTS as f64);
                    at(add(mul(u, cos), mul(v, sin)))
                })
                .collect(),
        )
    };
    match (first, second) {
        // Two cylinders on nearly one axis, one inside the other all along.
        (
            Implicit::Cylinder {
                origin,
                axis,
                radius,
            },
            Implicit::Cylinder {
                origin: other,
                axis: direction,
                radius: wide,
            },
        ) => {
            let from = sub(*other, *origin);
            let off = norm(sub(from, mul(*axis, dot(from, *axis))));
            let tilt = norm(cross(*axis, *direction));
            ((radius - wide).abs() > off + tilt * (size + norm(from)) + floor).then_some(None)
        }
        (
            Implicit::Plane { origin, normal },
            Implicit::Cone {
                apex,
                axis,
                sin,
                cos,
                ..
            },
        )
        | (
            Implicit::Cone {
                apex,
                axis,
                sin,
                cos,
                ..
            },
            Implicit::Plane { origin, normal },
        ) => {
            // Every ruling goes through the plane, on the nappe's side of the
            // apex, or the section is open.
            let level = dot(sub(*origin, *apex), *normal);
            let steep = dot(*axis, *normal);
            let flat = (1.0 - steep * steep).max(0.0).sqrt();
            if steep.abs() * cos <= flat * sin || level * steep <= 0.0 {
                return Some(None);
            }
            Some(round(*axis, &|out| {
                let ruling = add(mul(*axis, *cos), mul(out, *sin));
                add(*apex, mul(ruling, level / dot(ruling, *normal)))
            }))
        }
        (Implicit::Plane { origin, normal }, Implicit::Sphere { centre, radius })
        | (Implicit::Sphere { centre, radius }, Implicit::Plane { origin, normal }) => {
            let level = dot(sub(*centre, *origin), *normal);
            if (level.abs() - radius).abs() <= floor {
                return None;
            }
            if level.abs() > *radius {
                return Some(None);
            }
            let middle = sub(*centre, mul(*normal, level));
            let across = (radius * radius - level * level).sqrt();
            Some(round(*normal, &|out| add(middle, mul(out, across))))
        }
        (Implicit::Cylinder { .. } | Implicit::Cone { .. }, Implicit::Cone { .. })
        | (Implicit::Cone { .. }, Implicit::Cylinder { .. }) => {
            // Each surface's radius along the shared axis is a line: what it
            // is at the cone's apex and what it gains per millimetre.
            let (cone, other) = if matches!(second, Implicit::Cone { .. }) {
                (second, first)
            } else {
                (first, second)
            };
            let Implicit::Cone {
                apex,
                axis,
                sin,
                cos,
                ..
            } = cone
            else {
                unreachable!("one of the two is a cone");
            };
            let (origin, direction, start, gain) = match other {
                Implicit::Cylinder {
                    origin,
                    axis,
                    radius,
                } => (*origin, *axis, *radius, 0.0),
                Implicit::Cone {
                    apex,
                    axis: own,
                    sin,
                    cos,
                    ..
                } => (*apex, *own, 0.0, sin / cos),
                _ => unreachable!("a cylinder or a cone"),
            };
            let from = sub(origin, *apex);
            let along = dot(from, *axis);
            if norm(cross(*axis, direction)) > 1e-9 || norm(sub(from, mul(*axis, along))) > floor {
                return None;
            }
            let turned = dot(*axis, direction).signum();
            let slope = sin / cos;
            let other_gain = gain * turned;
            let other_start = start - other_gain * along;
            if (slope - other_gain).abs() < 1e-9 {
                return if other_start.abs() > floor {
                    Some(None)
                } else {
                    None
                };
            }
            let height = other_start / (slope - other_gain);
            let radius = slope * height;
            // Both nappes have to reach the height they meet at.
            if height <= 0.0 || (gain > 0.0 && (height - along) * turned <= 0.0) {
                return Some(None);
            }
            Some(round(*axis, &|out| {
                add(add(*apex, mul(*axis, height)), mul(out, radius))
            }))
        }
        _ => None,
    }
}

/// The closed curve two surfaces share through a point, walked all the way
/// round, with its first point again as its last.
fn round_trace(
    first: &Implicit,
    second: &Implicit,
    point: V,
    keys: [&str; 2],
    settings: &Settings,
    dec: &mut Decider,
) -> Result<Vec<V>, Refusal> {
    let heading = along(first, second, point).ok_or_else(|| {
        refuse(
            "boolean.tolerant-contact",
            format!("faces {} and {} touch without crossing", keys[0], keys[1]),
        )
    })?;
    let end = |inward: V, used: bool| End {
        point,
        inward,
        used,
        hit: None,
        apex: false,
    };
    let ends = [end(heading, true), end(mul(heading, -1.0), false)];
    let walked = walk(first, second, &ends, 0, true, settings, dec)?;
    let mut points = filled(first, second, walked.points).ok_or_else(|| {
        refuse(
            "boolean.tolerant-section",
            format!(
                "a closed curve that faces {} and {} share has no shape",
                keys[0], keys[1]
            ),
        )
    })?;
    let last = points.len() - 1;
    points[last] = points[0];
    Ok(points)
}

fn transverse_parallel_cylinders(first: &Surface, second: &Surface, dec: &mut Decider) -> bool {
    let (Surface::Cylinder(a), Surface::Cylinder(b)) = (first, second) else {
        return false;
    };
    if !matches!(
        dec.sign(&a.axis.cross(&b.axis).norm_squared()),
        Outcome::ProvenCoincident(_)
    ) {
        return false;
    }
    let offset = b.origin.minus(&a.origin).cross(&a.axis);
    let distance_sq = &offset.norm_squared() / &a.axis.norm_squared();
    let radial_dot = &(&distance_sq - &a.radius_sq) - &b.radius_sq;
    let scale = &a.radius_sq * &b.radius_sq;
    let threshold = rational(4.0 * (1.0 - FLATTEST * FLATTEST)).expect("finite angular threshold");
    let limit = &scale * &Real::from_rational(threshold);
    matches!(
        dec.sign(&(&limit - &(&radial_dot * &radial_dot))),
        Outcome::Proven(StrictSign::Positive)
    )
}

/// Adds the curves two faces share that cross no edge of either body: a
/// closed curve inside both faces, such as the outline a shallow cut leaves in a round.
///
/// Two planes share no such curve, and a plane and a cylinder share one
/// only where the cylinder's face goes all the way round ([`may_close`]).
/// A rim of one face that lies in the other, as the rim of a boss lies in
/// the face the boss stands on, is all the two surfaces share, so that pair
/// holds no closed curve either. For any other plane and cylinder, the one
/// curve they share is read at points round it ([`ring`]). Every other
/// pair of faces whose boxes meet is searched: the box they share is halved, and a cell is dropped when its middle is farther from
/// one of the two surfaces than the cell reaches. For a cell that is left,
/// the point of both surfaces next to its middle is read. The cell is
/// dropped when that point is outside one of the faces by more than the
/// cell reaches, and, once the cell is small, when the point is on a curve
/// already found. A point inside both faces that is on no curve found is on
/// a closed one, which is walked from there.
pub(super) fn unseen(
    operands: [&Operand; 2],
    contacts: &[Contact],
    certified: &Certified,
    traces: &mut Vec<PhysicalTrace>,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let [target, tool] = operands;
    // The pairs of a plane and a cylinder with a rim of one lying in the
    // other: the faces either side of an edge of a contact, each with the
    // other body's face of that contact.
    let mut resting = BTreeSet::new();
    for contact in contacts {
        let [face, tool_face] = contact.faces;
        for (edge, _) in target.faces[face].loops.iter().flatten() {
            for &(beside, ..) in &target.edges[*edge].uses {
                resting.insert([target.group_of[beside], tool.group_of[tool_face]]);
            }
        }
        for (edge, _) in tool.faces[tool_face].loops.iter().flatten() {
            for &(beside, ..) in &tool.edges[*edge].uses {
                resting.insert([target.group_of[face], tool.group_of[beside]]);
            }
        }
    }
    for face in target.physical_faces() {
        let target_face = &target.faces[face];
        let a = target.physical_bounds(face);
        for tool_index in tool.physical_faces() {
            let tool_face = &tool.faces[tool_index];
            let b = tool.physical_bounds(tool_index);
            dec.charge_work(1)?;
            // A certified record has no closed section left on that face.
            if boxes_apart(&a, &b) || certified.faces.contains(&face) {
                continue;
            }
            let (Some(first), Some(second)) = (&target_face.implicit, &tool_face.implicit) else {
                return Err(fitted_face(if target_face.implicit.is_none() {
                    target_face
                } else {
                    tool_face
                }));
            };
            if !may_close(operands, [face, tool_index], [first, second]) {
                continue;
            }
            let flat =
                matches!(first, Implicit::Plane { .. }) || matches!(second, Implicit::Plane { .. });
            if flat
                && !matches!(first, Implicit::Torus { .. })
                && !matches!(second, Implicit::Torus { .. })
                && resting.contains(&[face, tool_index])
            {
                continue;
            }
            let known = if settings.measured {
                known_ring(first, second, settings.floor, settings.size)
            } else {
                None
            };
            if matches!(known, Some(None)) {
                continue;
            }
            if let Some(ring) = known.flatten().or_else(|| ring(first, second)) {
                // One curve is all a plane and a cylinder share. A trace of
                // this pair is a part of it that ends at edges, so the
                // curve is not closed. With no trace, no edge of either
                // face goes through the other on the curve, so the curve is
                // in both faces all the way round or nowhere, and its
                // points say which.
                if traces.iter().any(|trace| trace.faces == [face, tool_index]) {
                    continue;
                }
                // The one closed curve of a plane that is all but along the
                // cylinder is longer than both bodies.
                if settings.measured
                    && let (Implicit::Plane { normal, .. }, Implicit::Cylinder { axis, radius, .. })
                    | (Implicit::Cylinder { axis, radius, .. }, Implicit::Plane { normal, .. }) =
                        (first, second)
                    && dot(*normal, *axis).abs() * settings.size < *radius
                {
                    continue;
                }
                if ring.is_empty() {
                    let ((Surface::Plane(plane), Surface::Cylinder(cylinder))
                    | (Surface::Cylinder(cylinder), Surface::Plane(plane))) =
                        (&target_face.surface, &tool_face.surface)
                    else {
                        unreachable!("a plane and cylinder produced the ring");
                    };
                    if matches!(
                        dec.sign(&plane.normal.dot(&cylinder.axis)),
                        Outcome::ProvenCoincident(_)
                    ) {
                        continue;
                    }
                    // The plane's distance from the cylinder's finite face:
                    // at a height along the axis it is the distance of the
                    // axis there, give or take the radius times the part of
                    // the plane's normal that lies across the axis. Where
                    // that never comes within the floor of zero, the plane
                    // is clear of the face, and the pair shares nothing.
                    let (at, normal, origin, axis, radius, span) = match (first, second) {
                        (
                            Implicit::Plane { origin: at, normal },
                            Implicit::Cylinder {
                                origin,
                                axis,
                                radius,
                            },
                        ) => (
                            *at,
                            *normal,
                            *origin,
                            *axis,
                            *radius,
                            axial_span(tool, tool_index, *origin, *axis),
                        ),
                        (
                            Implicit::Cylinder {
                                origin,
                                axis,
                                radius,
                            },
                            Implicit::Plane { origin: at, normal },
                        ) => (
                            *at,
                            *normal,
                            *origin,
                            *axis,
                            *radius,
                            axial_span(target, face, *origin, *axis),
                        ),
                        _ => unreachable!("a plane and cylinder produced the ring"),
                    };
                    let steep = dot(normal, axis);
                    let level = dot(sub(origin, at), normal);
                    let swing = radius * norm(sub(normal, mul(axis, steep)));
                    let ends = span.map(|height| level + height * steep);
                    let nearest = if ends[0] * ends[1] <= 0.0 {
                        0.0
                    } else {
                        ends[0].abs().min(ends[1].abs())
                    };
                    if nearest - swing > settings.floor {
                        continue;
                    }
                    return Err(refuse(
                        "boolean.tolerant-contact",
                        format!(
                            "faces {} and {} share a section too shallow to classify",
                            target_face.key, tool_face.key
                        ),
                    ));
                }
                let mut state = Place::Inside;
                'ring: for point in &ring {
                    for (operand, index) in [(target, face), (tool, tool_index)] {
                        dec.charge_work(1)?;
                        match operand.physical_place(
                            index,
                            *point,
                            settings.floor,
                            &settings.tolerance,
                            dec,
                        )? {
                            Place::Outside => {
                                state = Place::Outside;
                                break 'ring;
                            }
                            Place::Boundary => state = Place::Boundary,
                            Place::Inside => {}
                        }
                    }
                }
                if std::env::var_os("BORE_DEBUG").is_some() {
                    eprintln!(
                        "DEBUG ring {} {} {state:?} target {:?} tool {:?} at {:?}",
                        target_face.key,
                        tool_face.key,
                        ring.iter()
                            .map(|p| target.physical_place(
                                face,
                                *p,
                                settings.floor,
                                &settings.tolerance,
                                dec
                            ))
                            .collect::<Vec<_>>(),
                        ring.iter()
                            .map(|p| tool.physical_place(
                                tool_index,
                                *p,
                                settings.floor,
                                &settings.tolerance,
                                dec
                            ))
                            .collect::<Vec<_>>(),
                        ring[0]
                    );
                }
                match state {
                    Place::Outside => {}
                    Place::Boundary => {
                        return Err(refuse(
                            "boolean.tolerant-contact",
                            format!(
                                "faces {} and {} share a curve that runs within tolerance of a boundary without crossing it",
                                target_face.key, tool_face.key
                            ),
                        ));
                    }
                    Place::Inside => {
                        let point = ring[0];
                        let points = round_trace(
                            first,
                            second,
                            point,
                            [&target_face.key, &tool_face.key],
                            settings,
                            dec,
                        )?;
                        traces.push(PhysicalTrace {
                            faces: [face, tool_index],
                            points,
                            ends: None,
                            shift: [0.0; 2],
                        });
                    }
                }
                continue;
            }
            #[expect(
                clippy::float_cmp,
                reason = "the axial shortcut requires a zero cross product"
            )]
            if let (
                Implicit::Cylinder {
                    origin,
                    axis,
                    radius,
                },
                Implicit::Cylinder {
                    origin: other_origin,
                    axis: other_axis,
                    radius: other_radius,
                },
            ) = (first, second)
            {
                let axial_cross = cross(*axis, *other_axis);
                let radial = norm(cross(sub(*origin, *other_origin), *axis));
                let inner = (radius - other_radius).abs();
                if axial_cross == [0.0; 3]
                    && (inner > radial + settings.floor
                        || radial > radius + other_radius + settings.floor
                        || spans_apart(
                            axial_span(target, face, *origin, *axis),
                            axial_span(tool, tool_index, *origin, *axis),
                            settings.floor,
                        ))
                {
                    continue;
                }
                if norm(axial_cross) <= 32.0 * f64::EPSILON
                    && inner + settings.floor < radial
                    && radial + settings.floor < radius + other_radius
                    && transverse_parallel_cylinders(&target_face.surface, &tool_face.surface, dec)
                {
                    continue;
                }
            }
            let margin = settings.floor;
            // A cell this small holds one shared curve at most: a sixteenth
            // of the tighter radius of the two surfaces.
            let fine = match (first.radius(), second.radius()) {
                (Some(a), Some(b)) => a.min(b),
                (Some(a), None) | (None, Some(a)) => a,
                (None, None) => continue,
            } / 16.0;
            let finest = (fine / 8.0).max(64.0 * margin);
            let low: V = std::array::from_fn(|axis| a[0][axis].max(b[0][axis]));
            let high: V = std::array::from_fn(|axis| a[1][axis].min(b[1][axis]));
            let mut pending = vec![(lerp(low, high, 0.5), mul(sub(high, low), 0.5))];
            // Curves of the two surfaces that are not in both faces.
            let mut elsewhere: Vec<Vec<V>> = Vec::new();
            for visited in 0.. {
                let Some((centre, half)) = pending.pop() else {
                    if std::env::var_os("BORE_DEBUG").is_some() && visited > 20_000 {
                        eprintln!(
                            "DEBUG unseen {} {:?} / {} cells {visited} fine {fine}",
                            target_face.key, first, tool_face.key
                        );
                    }
                    break;
                };
                if visited == 200_000 && std::env::var_os("BORE_DEBUG").is_some() {
                    eprintln!(
                        "DEBUG unseen long {} {:?} / {} {:?} fine {fine} finest {finest} at {centre:?} half {half:?}",
                        target_face.key, first, tool_face.key, second
                    );
                }
                if visited == 1_000_000 {
                    return Err(refuse(
                        "boolean.tolerant-section",
                        format!(
                            "faces {} and {} exceed the closed section search limit",
                            target_face.key, tool_face.key
                        ),
                    ));
                }
                dec.charge_work(1)?;
                let reach = norm(half);
                if first.signed(centre).abs() > reach + margin
                    || second.signed(centre).abs() > reach + margin
                {
                    continue;
                }
                let near = onto(first, second, centre)
                    .filter(|point| distance(*point, centre) <= 3.0 * reach);
                // On measured bodies a curve is followed once, all the way,
                // and its points say whether it is in both faces.
                if settings.measured
                    && reach <= fine
                    && let Some(point) = near
                {
                    let known = traces
                        .iter()
                        .filter(|trace| trace.faces == [face, tool_index])
                        .any(|trace| {
                            off_trace(&trace.points, point) <= 2.0 * reach + settings.reach
                        })
                        || elsewhere
                            .iter()
                            .any(|points| off_trace(points, point) <= 2.0 * reach + margin);
                    if known {
                        continue;
                    }
                    if let Some((points, closed)) =
                        component(first, second, point, [low, high], dec)?
                    {
                        let mut state = Place::Inside;
                        let stride = (points.len() / 32).max(1);
                        'along: for point in points.iter().step_by(stride) {
                            for (operand, index) in [(target, face), (tool, tool_index)] {
                                match operand.physical_place(
                                    index,
                                    *point,
                                    margin,
                                    &settings.tolerance,
                                    dec,
                                )? {
                                    Place::Outside => {
                                        state = Place::Outside;
                                        break 'along;
                                    }
                                    Place::Boundary => state = Place::Boundary,
                                    Place::Inside => {}
                                }
                            }
                        }
                        match state {
                            Place::Inside if closed => {
                                let points = round_trace(
                                    first,
                                    second,
                                    point,
                                    [&target_face.key, &tool_face.key],
                                    settings,
                                    dec,
                                )?;
                                traces.push(PhysicalTrace {
                                    faces: [face, tool_index],
                                    points,
                                    ends: None,
                                    shift: [0.0; 2],
                                });
                            }
                            Place::Boundary if closed => {
                                return Err(refuse(
                                    "boolean.tolerant-contact",
                                    format!(
                                        "faces {} and {} share a curve that runs within tolerance of a boundary without crossing it",
                                        target_face.key, tool_face.key
                                    ),
                                ));
                            }
                            _ => elsewhere.push(points),
                        }
                        continue;
                    }
                }
                if let Some(point) = near {
                    // A small cell on a curve already found holds nothing
                    // else.
                    if reach <= fine {
                        let known = traces
                            .iter()
                            .filter(|trace| trace.faces == [face, tool_index])
                            .any(|trace| {
                                off_trace(&trace.points, point) <= 2.0 * reach + settings.reach
                            });
                        if known {
                            continue;
                        }
                    }
                    // Outside one face by more than the cell and the point
                    // are across: nothing of the cell is in both faces.
                    let mut outside = false;
                    for (operand, index) in [(target, face), (tool, tool_index)] {
                        if operand.clearance(index, point) > 4.0 * reach + settings.reach
                            && operand.physical_place(
                                index,
                                point,
                                margin,
                                &settings.tolerance,
                                dec,
                            )? == Place::Outside
                        {
                            outside = true;
                            break;
                        }
                    }
                    if outside {
                        continue;
                    }
                    if reach <= fine {
                        let places = [
                            target.physical_place(face, point, margin, &settings.tolerance, dec)?,
                            tool.physical_place(
                                tool_index,
                                point,
                                margin,
                                &settings.tolerance,
                                dec,
                            )?,
                        ];
                        match places {
                            [Place::Inside, Place::Inside] => {
                                let points = round_trace(
                                    first,
                                    second,
                                    point,
                                    [&target_face.key, &tool_face.key],
                                    settings,
                                    dec,
                                )?;
                                traces.push(PhysicalTrace {
                                    faces: [face, tool_index],
                                    points,
                                    ends: None,
                                    shift: [0.0; 2],
                                });
                                continue;
                            }
                            [Place::Outside, _] | [_, Place::Outside] => {}
                            _ if reach <= finest => {
                                return Err(refuse(
                                    "boolean.tolerant-contact",
                                    format!(
                                        "faces {} and {} share a curve that runs within tolerance of a boundary without crossing it",
                                        target_face.key, tool_face.key
                                    ),
                                ));
                            }
                            _ => {}
                        }
                    }
                }
                if reach <= finest {
                    let mut outside = false;
                    for (operand, index, surface, opposite, other, other_index) in [
                        (target, face, first, second, tool, tool_index),
                        (tool, tool_index, second, first, target, face),
                    ] {
                        if let Some(normal) = surface.gradient(centre) {
                            let signed = surface.signed(centre);
                            let foot = sub(centre, mul(normal, signed));
                            if operand.clearance(index, foot) > reach + signed.abs() + margin
                                && operand.physical_place(
                                    index,
                                    foot,
                                    margin,
                                    &settings.tolerance,
                                    dec,
                                )? == Place::Outside
                            {
                                outside = true;
                                break;
                            }
                            if near.is_none()
                                && opposite.signed(foot).abs() <= margin
                                && opposite.gradient(foot).is_some_and(|other_normal| {
                                    norm(cross(normal, other_normal)) < FLATTEST
                                })
                                && operand.physical_place(
                                    index,
                                    foot,
                                    margin,
                                    &settings.tolerance,
                                    dec,
                                )? != Place::Outside
                                && other.physical_place(
                                    other_index,
                                    foot,
                                    margin,
                                    &settings.tolerance,
                                    dec,
                                )? != Place::Outside
                            {
                                return Err(refuse(
                                    "boolean.tolerant-contact",
                                    format!(
                                        "faces {} and {} approach within tolerance without crossing",
                                        target_face.key, tool_face.key
                                    ),
                                ));
                            }
                        }
                    }
                    if outside {
                        continue;
                    }
                    if reach <= margin {
                        return Err(refuse(
                            "boolean.tolerant-contact",
                            format!(
                                "faces {} and {} approach within tolerance without a proved separation or a clean crossing",
                                target_face.key, tool_face.key
                            ),
                        ));
                    }
                }
                for corner in 0..8 {
                    let quarter = mul(half, 0.5);
                    let shift: V = std::array::from_fn(|axis| {
                        if corner >> axis & 1 == 1 {
                            quarter[axis]
                        } else {
                            -quarter[axis]
                        }
                    });
                    pending.push((add(centre, shift), quarter));
                }
            }
        }
    }
    Ok(())
}

/// The place in a face's boundary of the use that arrives at a vertex.
fn incoming(operand: &Operand, face: usize, vertex: usize) -> Option<(usize, usize)> {
    operand.faces[face]
        .loops
        .iter()
        .enumerate()
        .find_map(|(row, edges)| {
            edges
                .iter()
                .position(|&(edge, sense)| {
                    operand.edges[edge].ends[usize::from(sense == catallax_topology::Sense::Same)]
                        == vertex
                })
                .map(|slot| (row, slot))
        })
}

/// A point where a traced curve passes a chart ruling: the ruling is cut
/// there, at the vertex the curve's two pieces share.
pub(super) struct Split {
    pub side: Side,
    pub edge: usize,
    /// The ruling's parameter at the point.
    pub at: f64,
    pub vertex: usize,
}

/// A point a traced curve is cut at: one of its two ends, or a point where
/// it passes a chart ruling.
#[derive(Clone)]
struct Stop {
    /// Where along the trace: the number of the point before it, plus its
    /// share of the way to the next.
    place: f64,
    point: V,
    vertex: usize,
    /// For each body, the chart ruling of its face the curve is on here.
    rulings: [Option<usize>; 2],
    /// The rim crossing here, at an end of the trace.
    crossing: Option<usize>,
}

/// Where a traced curve passes a chart ruling of one of its two faces: the
/// place along the trace and the point, for each passing.
///
/// The ruling is a line on `surface`. A point of the curve next to it is on
/// one side of it or the other across the face, and the curve passes where
/// two points either side follow each other. A curve that comes to the
/// ruling and leaves on the side it came from does not pass it. `None`
/// where the reading fails.
fn passes(
    first: &Implicit,
    second: &Implicit,
    points: &[V],
    closed: bool,
    side: &dyn Fn(V) -> Option<f64>,
) -> Option<Vec<(f64, V)>> {
    let sign = |p: V| {
        side(p).map(|h| {
            if h > CHART_JOIN {
                1i8
            } else if h < -CHART_JOIN {
                -1
            } else {
                0
            }
        })
    };
    // A closed trace repeats its first point as its last.
    let count = if closed {
        points.len() - 1
    } else {
        points.len()
    };
    let signs: Vec<_> = points[..count].iter().map(|p| sign(*p)).collect();
    let (start, steps) = if closed {
        match signs.iter().position(|sign| *sign != Some(0)) {
            Some(start) => (start, count + 1),
            None => return Some(Vec::new()),
        }
    } else {
        (0, count)
    };
    let mut found = Vec::new();
    let mut last: Option<(usize, i8)> = None;
    for step in 0..steps {
        let index = (start + step) % count;
        match signs[index] {
            None => last = None,
            Some(0) => {}
            Some(now) => {
                if let Some((from, before)) = last
                    && before != now
                {
                    // The span the curve changes side in: the first whose
                    // far end is not on the side the curve came from.
                    let mut span = from;
                    loop {
                        let next = points[span + 1];
                        if side(next)? * f64::from(before) <= 0.0 || (span + 1) % count == index {
                            break;
                        }
                        span = (span + 1) % count;
                    }
                    let on = |share: f64| {
                        onto(first, second, lerp(points[span], points[span + 1], share))
                    };
                    let (mut low, mut high) = (0.0f64, 1.0f64);
                    for _ in 0..64 {
                        let middle = 0.5 * (low + high);
                        if side(on(middle)?)? * f64::from(before) > 0.0 {
                            low = middle;
                        } else {
                            high = middle;
                        }
                    }
                    let share = 0.5 * (low + high);
                    found.push((span as f64 + share, on(share)?));
                }
                last = Some((index, now));
            }
        }
    }
    Some(found)
}

/// How far a point is to one side of a straight ruling, for a point between
/// the ruling's ends on the ruling's side of the surface.
fn beside_ruling<'a>(
    ruling: &OperandEdge,
    surface: &'a Implicit,
) -> Option<impl Fn(V) -> Option<f64> + 'a> {
    let [a, b] = ruling.range.map(|t| ruling.path.point(t));
    let length = distance(a, b);
    let along = unit(sub(b, a))?;
    let normal = surface.gradient(a)?;
    let across = unit(cross(along, normal))?;
    Some(move |p: V| {
        let from = sub(p, a);
        let run = dot(from, along);
        (run >= -CHART_JOIN
            && run <= length + CHART_JOIN
            && surface.gradient(p).is_some_and(|n| dot(n, normal) > 0.5))
        .then(|| dot(from, across))
    })
}

/// How far a point is to one side of a seam or a ruling of any chart, read
/// in the chart: the parameter the line runs across, less the line's own,
/// in millimetres. `None` more than a quarter turn away.
fn beside_seam(operand: &Operand, edge: usize) -> Option<impl Fn(V) -> Option<f64> + '_> {
    let &(face, row, slot) = operand.edges[edge].uses.first()?;
    let owner = &operand.faces[face];
    let sheet = owner.sheet()?;
    let [a, b] = owner.trim_ends(row, slot)?;
    let axis = usize::from((a[1] - b[1]).abs() < (a[0] - b[0]).abs());
    let turn = owner.turn(axis);
    Some(move |p: V| {
        let uv = sheet.parameters(p)?;
        let share = (uv[1 - axis] - a[1 - axis]) / (b[1 - axis] - a[1 - axis]);
        let mut away = uv[axis] - (a[axis] + share.clamp(0.0, 1.0) * (b[axis] - a[axis]));
        if let Some(turn) = turn {
            away -= (away / turn).round() * turn;
            if away.abs() > 0.25 * turn {
                return None;
            }
        }
        let step = 1e-4 * if away > 0.0 { -1.0 } else { 1.0 };
        let mut beside = uv;
        beside[axis] += step;
        Some(away * distance(sheet.point(uv), sheet.point(beside)) / step.abs())
    })
}

/// The traced curves as edges on the charts: each curve cut where it
/// passes a chart ruling of either of its two faces, and each piece put in
/// the charts that hold it. Returns the pieces, and the points the rulings
/// are cut at.
///
/// Nothing is found or paired here. Every curve was traced on the physical
/// faces ([`physical_traces`], [`unseen`]). A ruling only says where a
/// curve goes from one chart to the next. A curve that lies along a ruling
/// is that ruling, and makes no edge of its own on the ruling's body.
pub(super) fn chords(
    operands: [&Operand; 2],
    crossings: &[Crossing],
    traces: Vec<PhysicalTrace>,
    vertices: &mut Vertices,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<(Vec<Chord>, Vec<Split>), Refusal> {
    let mut found = Vec::new();
    let mut splits = Vec::new();
    for trace in traces {
        dec.charge_work(trace.points.len() as u64)?;
        let closed = trace.ends.is_none();
        let surfaces = [0, 1].map(|i| {
            operands[i]
                .surface_of(trace.faces[i])
                .expect("a traced face has a surface")
                .offset(trace.shift[i])
        });
        let [first, second] = &surfaces;
        let lost = |why: &str| {
            refuse(
                "boolean.tolerant-section",
                format!(
                    "the curve that faces {} and {} share {why}",
                    operands[0].faces[trace.faces[0]].key, operands[1].faces[trace.faces[1]].key
                ),
            )
        };
        let short = || {
            refuse(
                "boolean.tolerant-seam",
                format!(
                    "the curve that faces {} and {} share passes a chart ruling within tolerance of its end or of another ruling",
                    operands[0].faces[trace.faces[0]].key, operands[1].faces[trace.faces[1]].key
                ),
            )
        };
        let points = if closed {
            trace.points
        } else {
            filled(first, second, trace.points).ok_or_else(|| lost("has no shape"))?
        };
        let points = if settings.measured {
            let sheets: Vec<_> = [0, 1]
                .into_iter()
                .map(|i| &operands[i].faces[trace.faces[i]])
                .filter(|face| {
                    matches!(
                        face.implicit,
                        Some(Implicit::Cone { .. } | Implicit::Cylinder { .. })
                    )
                })
                .filter_map(super::operand::OperandFace::sheet)
                .collect();
            steady(first, second, points, &sheets, dec)?
        } else {
            points
        };

        // Where the curve passes a ruling of either face, and the ruling
        // it lies along where it is one.
        let mut shared = [None, None];
        let mut stops: Vec<Stop> = Vec::new();
        for side in [Side::Target, Side::Tool] {
            let operand = operands[side as usize];
            for ruling in operand.rulings(trace.faces[side as usize]) {
                dec.charge_work(points.len() as u64)?;
                let edge = &operand.edges[ruling];
                // A measured seam is off its surface by its tolerance.
                let join = if settings.measured {
                    settings.floor + 4.0 * edge.tolerance
                } else {
                    CHART_JOIN
                };
                if !closed
                    && points
                        .iter()
                        .all(|p| edge.path.nearest(*p, edge.range).0 <= join)
                {
                    shared[side as usize] = Some(ruling);
                    continue;
                }
                let passed = if settings.measured {
                    beside_seam(operand, ruling)
                        .and_then(|beside| passes(first, second, &points, closed, &beside))
                } else {
                    beside_ruling(edge, &surfaces[side as usize])
                        .and_then(|beside| passes(first, second, &points, closed, &beside))
                }
                .ok_or_else(|| lost("has no reading across a chart ruling"))?;
                for (place, point) in passed {
                    let (gap, at) = edge.path.nearest(point, edge.range);
                    if gap > join {
                        if settings.measured {
                            // Past the end of this ruling.
                            continue;
                        }
                        return Err(lost("leaves a chart ruling where it passes it"));
                    }
                    let vertex = match stops
                        .iter_mut()
                        .find(|stop| distance(stop.point, point) <= CHART_JOIN)
                    {
                        Some(stop) => {
                            stop.rulings[side as usize] = Some(ruling);
                            stop.vertex
                        }
                        None => {
                            let vertex = vertices.add(point);
                            let mut rulings = [None, None];
                            rulings[side as usize] = Some(ruling);
                            stops.push(Stop {
                                place,
                                point,
                                vertex,
                                rulings,
                                crossing: None,
                            });
                            vertex
                        }
                    };
                    splits.push(Split {
                        side,
                        edge: ruling,
                        at,
                        vertex,
                    });
                }
            }
        }
        stops.sort_by(|a, b| a.place.total_cmp(&b.place));

        let spans = points.len() - 1;
        match trace.ends {
            Some(hits) => {
                let end = |hit: usize, place: f64| {
                    let crossing = &crossings[hit];
                    let mut rulings = [None, None];
                    rulings[crossing.side.other() as usize] =
                        crossing.chart.map(|(ruling, _)| ruling);
                    Stop {
                        place,
                        point: vertices.points[crossing.vertex],
                        vertex: crossing.vertex,
                        rulings,
                        crossing: Some(hit),
                    }
                };
                let (from, to) = (end(hits[0], 0.0), end(hits[1], spans as f64));
                stops.insert(0, from);
                stops.push(to);
            }
            None if stops.is_empty() => {
                // A closed curve inside one chart of each face.
                let mut faces = trace.faces;
                for side in 0..2 {
                    faces[side] =
                        chart_of(operands[side], trace.faces[side], points[0], settings, dec)?
                            .ok_or_else(|| lost("is in no chart of a face"))?;
                }
                let vertex = vertices.add(points[0]);
                let (chain, segments) = shaped(
                    first,
                    second,
                    &points,
                    [vertex, vertex],
                    settings.fit(operands, faces),
                    vertices,
                    dec,
                )?;
                found.push(Chord {
                    faces,
                    chain,
                    segments,
                    ends: None,
                    rulings: [None, None],
                });
                continue;
            }
            None => {
                // A closed curve that passes a ruling comes back through
                // one, so it has two pieces at least.
                if stops.len() < 2 {
                    return Err(lost("passes a chart ruling once"));
                }
                let mut again = stops[0].clone();
                again.place += spans as f64;
                stops.push(again);
            }
        }

        for pair in stops.windows(2) {
            let (from, to) = (&pair[0], &pair[1]);
            let mut piece = vec![from.point];
            let mut index = from.place.floor() as usize + 1;
            while (index as f64) < to.place {
                let p = points[if closed { index % spans } else { index }];
                if distance(p, from.point) > settings.floor
                    && distance(p, to.point) > settings.floor
                {
                    piece.push(p);
                }
                index += 1;
            }
            piece.push(to.point);
            let length: f64 = piece.windows(2).map(|w| distance(w[0], w[1])).sum();
            if length <= settings.floor {
                return Err(short());
            }
            let piece = filled(first, second, piece).ok_or_else(|| lost("has no shape"))?;
            let middle = piece[piece.len() / 2];
            let mut faces = trace.faces;
            for side in 0..2 {
                faces[side] = chart_of(operands[side], trace.faces[side], middle, settings, dec)?
                    .ok_or_else(|| lost("has a part in no chart of a face"))?;
            }
            // For each end and each body, the use on the boundary of the
            // piece's chart that the end is on.
            let mut ends = [[None, None]; 2];
            for (end, stop) in [from, to].into_iter().enumerate() {
                for side in [Side::Target, Side::Tool] {
                    if shared[side as usize].is_some() {
                        continue;
                    }
                    let (operand, chart) = (operands[side as usize], faces[side as usize]);
                    let on = |edge: usize| {
                        operand.edges[edge]
                            .uses
                            .iter()
                            .find(|(face, ..)| *face == chart)
                            .map(|&(_, row, slot)| (row, slot))
                    };
                    let crossed = stop
                        .crossing
                        .map(|hit| &crossings[hit])
                        .filter(|crossing| crossing.side == side);
                    ends[end][side as usize] = if let Some(crossing) = crossed {
                        let at_end = operand.edges[crossing.edge]
                            .ends
                            .into_iter()
                            .find(|&end| vertices.of(side, end) == crossing.vertex);
                        let found = match at_end {
                            Some(end) => incoming(operand, chart, end),
                            None => on(crossing.edge),
                        };
                        Some(found.ok_or_else(|| lost("ends on no boundary of its chart"))?)
                    } else if let Some(ruling) = stop.rulings[side as usize] {
                        Some(on(ruling).ok_or_else(|| lost("passes a ruling of another chart"))?)
                    } else {
                        None
                    };
                }
            }
            let (chain, segments) = shaped(
                first,
                second,
                &piece,
                [from.vertex, to.vertex],
                settings.fit(operands, faces),
                vertices,
                dec,
            )?;
            found.push(Chord {
                faces,
                chain,
                segments,
                ends: Some(ends),
                rulings: shared,
            });
        }
    }
    Ok((found, splits))
}

/// The chart of a physical face that a point of the face is in.
fn chart_of(
    operand: &Operand,
    face: usize,
    point: V,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<Option<usize>, Refusal> {
    for &chart in operand.charts(face) {
        if operand.place(chart, point, CHART_JOIN, &settings.tolerance, dec)? == Place::Inside {
            return Ok(Some(chart));
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hole::{HoleBand, HoleTool, through_tolerant::through};
    use catallax_recipe::HolePart;
    use catallax_shapes::{RPoint3, RVector3};
    use catallax_topology::{Model, block_in_frame, numerical::build_with_native_trims};

    #[test]
    fn a_bore_far_from_origin_has_two_complete_physical_rims() {
        let mut dec = Decider::default();
        let mut model = Model::new();
        let ratio = |a, b| Rational::from_ratio(a, b).unwrap();
        let axis = RVector3::new(ratio(12, 25), ratio(-16, 25), ratio(15, 25));
        let across = RVector3::new(ratio(4, 5), ratio(3, 5), 0.into());
        let second = axis.cross(&across);
        let center = RPoint3::new(100_000_000.into(), 100_000_000.into(), 100_000_000.into());
        let corner = center
            .plus(&across.scaled(&(-10).into()))
            .plus(&second.scaled(&(-10).into()));
        let block = block_in_frame(
            &mut model,
            &corner,
            &[
                across.scaled(&20.into()),
                second.scaled(&20.into()),
                axis.scaled(&10.into()),
            ],
        )
        .unwrap();
        let (definition, trims) = crate::numerical_embedding::definition_from_exact_model(
            &model,
            block,
            "bore stock".into(),
            &ratio(1, 10_000),
            &mut dec,
        )
        .unwrap();
        let source =
            build_with_native_trims(definition, trims, Default::default(), &mut dec).unwrap();
        let tool = HoleTool {
            point: center.to_real(),
            axis: axis.to_real(),
            reference: across.to_real(),
            bands: vec![HoleBand {
                depth: [Real::from_i64(-1), Real::from_i64(11)],
                radius: [Real::from_i64(3), Real::from_i64(3)],
                part: HolePart::Wall,
                end: Vec::new(),
            }],
        };
        let drilled = through(&source, "drilled/a", &tool, &mut dec).unwrap();
        for (joins, run_count, part_count, closed) in [
            (ChartJoins::Periodic, 1, 4, true),
            (ChartJoins::CylinderRulings, 4, 1, false),
        ] {
            let operand = Operand::read(
                drilled.body.definition(),
                drilled.body.native_trims(),
                &|_| 0.0,
                joins,
                &mut dec,
            )
            .unwrap();
            let runs = physical_runs(&operand, joins, &mut dec);
            for ring in 0..2 {
                let prefix = format!("drilled/a/ring/{ring}/arc");
                let matching: Vec<_> = runs
                    .iter()
                    .filter(|run| {
                        run.parts
                            .iter()
                            .any(|&(edge, ..)| operand.edges[edge].key.starts_with(&prefix))
                    })
                    .collect();
                assert_eq!(matching.len(), run_count, "ring {ring}");
                for run in matching {
                    assert_eq!(run.parts.len(), part_count, "ring {ring}");
                    assert_eq!(run.closed, closed, "ring {ring}");
                }
            }
        }
    }
}
