//! Where the two boundaries meet: the points at which an edge of one body
//! goes through a face of the other, and the curves two faces share between
//! those points.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Outcome, Rational, Real, Refusal};
use catallax_shapes::{Circle, Curve, Line, Point3, Surface};

use super::geometry::{
    FLATTEST, Implicit, Meeting, Path, V, add, cross, distance, dot, lerp, meetings, mul, norm,
    sub, unit,
};
use super::operand::{Operand, Place};
use super::{CHART_JOIN, Settings, Side, Vertices, refuse};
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
    /// The face of the other body.
    pub face: usize,
    /// The vertex made here.
    pub vertex: usize,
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
    pub ruling: Option<(Side, usize)>,
}

type FaceUses = [Option<(usize, usize)>; 2];

/// One end of a shared curve, before the curve is known.
struct End {
    vertex: usize,
    point: V,
    uses: FaceUses,
    /// The direction the curve leaves the end in, into both faces.
    inward: V,
    used: bool,
}

/// A box round the piece of a path between two parameters.
fn path_box(path: &Path, [a, b]: [f64; 2], slack: f64) -> [V; 2] {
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
        Path::Spline { .. } => {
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
        Path::Spline { .. } => None,
    }
}

/// What refuses where the construction would have to cut a fitted face.
pub(super) fn fitted_face(key: &str) -> Refusal {
    refuse(
        "boolean.tolerant-fitted-face",
        format!(
            "the tool reaches face {key} on a fitted spline carrier, which has no construction in this slice"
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
    if let (Path::Circle(a), Path::Circle(b)) = (a, b)
        && (a.radius - b.radius).abs() > distance(a.center, b.center) + margin
    {
        return Ok(true);
    }
    for (line, range, circle) in [(a, ar, b), (b, br, a)] {
        if let (Path::Line { .. }, Path::Circle(circle)) = (line, circle) {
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
    let [target_runs, tool_runs] = operands.map(physical_runs);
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
            if norm(cross(*normal, *tool_normal)) > 1e-9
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
struct PhysicalRun {
    parts: Vec<(usize, f64)>,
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

fn physical_runs(operand: &Operand) -> Vec<PhysicalRun> {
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
        let mut parts = vec![(index, 0.0)];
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
            let (part, offset) = parts[read];
            read += 1;
            let piece = &operand.edges[part];
            for (vertex, t) in piece.ends.into_iter().zip(piece.range) {
                if !join[vertex] {
                    continue;
                }
                for &next in &at_vertex[vertex] {
                    let candidate = &operand.edges[next];
                    if seen.contains(&next)
                        || !edge.curve.same_definition(&candidate.curve)
                        || faces(next) != face_pair
                    {
                        continue;
                    }
                    let at = candidate.range[usize::from(candidate.ends[1] == vertex)];
                    let offset = if period == 0.0 {
                        0.0
                    } else {
                        ((t + offset - at) / period).round() * period
                    };
                    if (t + parts[read - 1].1 - at - offset).abs() * edge.path.speed() > CHART_JOIN
                    {
                        continue;
                    }
                    seen.insert(next);
                    parts.push((next, offset));
                    for t in candidate.range {
                        range[0] = range[0].min(t + offset);
                        range[1] = range[1].max(t + offset);
                    }
                }
            }
        }
        let closed =
            period != 0.0 && (range[1] - range[0] - period).abs() * edge.path.speed() <= CHART_JOIN;
        runs.push(PhysicalRun {
            parts,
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

pub(super) fn crossings(
    operands: [&Operand; 2],
    contacts: &[Contact],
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
        for run in physical_runs(own) {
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
                {
                    continue;
                }
                let operand_face = &other.faces[face];
                let implicit = operand_face
                    .implicit
                    .as_ref()
                    .ok_or_else(|| fitted_face(&operand_face.key))?;
                if separated(&edge.path, run.range, other, face, implicit, margin) {
                    continue;
                }
                for hit in meetings(&edge.path, search, implicit, margin, FLATTEST, dec)? {
                    match hit {
                        Meeting::Through { at, .. } => {
                            if run.closed && (at < low - CHART_JOIN || at >= high - CHART_JOIN) {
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
                                    let &(index, offset) = run
                                        .parts
                                        .iter()
                                        .find(|&&(idx, offset)| {
                                            let [a, b] = own.edges[idx].range;
                                            at >= a.min(b) + offset - CHART_JOIN
                                                && at <= a.max(b) + offset + CHART_JOIN
                                        })
                                        .expect("physical range is covered by its edge pieces");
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
    Ok(found)
}

pub(super) fn assembly_crossings(
    operands: [&Operand; 2],
    hits: Vec<PhysicalCrossing>,
    vertices: &mut Vertices,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<Vec<Crossing>, Refusal> {
    let mut found = Vec::new();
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
    for hit in hits {
        let [a, b] = [hit.side as usize, hit.side.other() as usize];
        let (edge, part) = by_origin[a]
            .get(hit.origin.as_str())
            .into_iter()
            .flatten()
            .copied()
            .find(|(_, edge)| {
                hit.at >= edge.range[0].min(edge.range[1]) - CHART_JOIN
                    && hit.at <= edge.range[0].max(edge.range[1]) + CHART_JOIN
            })
            .ok_or_else(|| {
                refuse(
                    "boolean.tolerant-seam",
                    "a classified crossing has no rim trim",
                )
            })?;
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
        let end = part
            .ends
            .into_iter()
            .find(|&end| distance(operands[a].vertices[end], hit.point) <= CHART_JOIN);
        let vertex = match end {
            Some(end) => vertices.of(hit.side, end),
            None => vertices.add(hit.point),
        };
        found.push(Crossing {
            side: hit.side,
            edge,
            at: hit.at,
            face,
            vertex,
            chart,
        });
    }

    for side in [Side::Target, Side::Tool] {
        let (own, other) = (operands[side as usize], operands[side.other() as usize]);
        for (index, edge) in own
            .edges
            .iter()
            .enumerate()
            .filter(|(_, edge)| edge.chart_only)
        {
            dec.charge_work(1)?;
            let bounds = path_box(&edge.path, edge.range, CHART_JOIN);
            for face in other.physical_faces() {
                if boxes_apart(&bounds, &other.physical_bounds(face)) {
                    continue;
                }
                let Some(shape) = &other.faces[face].implicit else {
                    continue;
                };
                if separated(&edge.path, edge.range, other, face, shape, CHART_JOIN) {
                    continue;
                }
                if let Implicit::Cylinder {
                    origin,
                    axis,
                    radius,
                } = *shape
                    && radial(&edge.path, edge.range, origin, axis).is_some_and(|[lo, hi]| {
                        lo >= radius - CHART_JOIN && hi <= radius + CHART_JOIN
                    })
                {
                    continue;
                }
                for hit in meetings(&edge.path, edge.range, shape, CHART_JOIN, 0.0, dec)? {
                    let Meeting::Through { at, .. } = hit else {
                        continue;
                    };
                    let point = edge.path.point(at);
                    if found.iter().any(|crossing| {
                        distance(vertices.points[crossing.vertex], point) <= CHART_JOIN
                            && ((crossing.side != side
                                && crossing.chart.is_some_and(|(ruling, _)| ruling == index))
                                || (crossing.side == side
                                    && crossing.edge == index
                                    && other.group_of[crossing.face] == face))
                    }) {
                        continue;
                    }
                    for &chart in other.charts(face) {
                        if other.place(chart, point, CHART_JOIN, &settings.tolerance, dec)?
                            != Place::Inside
                        {
                            continue;
                        }
                        let point = crossing_point(own, index, shape, point, settings.reach);
                        let receiver = other.chart_edge(chart, point, CHART_JOIN);
                        let vertex = vertices.add(point);
                        found.push(Crossing {
                            side,
                            edge: index,
                            at,
                            face: chart,
                            vertex,
                            chart: receiver,
                        });
                        break;
                    }
                }
            }
        }
    }
    Ok(found)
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
    let lost = |why: &str| refuse("boolean.tolerant-section", why.to_owned());
    let mut p = onto(first, second, ends[start].point)
        .ok_or_else(|| lost("a crossing is not on the curve its two faces share"))?;
    let mut heading =
        along(first, second, p).ok_or_else(|| lost("two faces touch along their shared curve"))?;
    if dot(heading, ends[start].inward) < 0.0 {
        heading = mul(heading, -1.0);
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
            if off > 0.25 * length + settings.reach {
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
/// A piece runs one way along the line between its own two ends: no step
/// of it is more than sixty degrees off that line, so the distance along
/// the line reads it. And a piece turns by little more than half a radian
/// in all, so it is evenly curved and a few spans fit it: a piece with a
/// tight turn at one end of a long gentle stretch would need hundreds.
fn one_way(points: &[V]) -> Vec<usize> {
    let mut cuts = vec![0];
    let mut from = 0;
    let mut turned = 0.0;
    for at in 1..points.len() - 1 {
        let (Some(before), Some(after), Some(direction)) = (
            unit(sub(points[at], points[at - 1])),
            unit(sub(points[at + 1], points[at])),
            unit(sub(points[at + 1], points[from])),
        ) else {
            continue;
        };
        turned += libm::acos(dot(before, after).clamp(-1.0, 1.0));
        let runs = (from..=at).all(|i| {
            let step = sub(points[i + 1], points[i]);
            dot(step, direction) > 0.5 * norm(step)
        });
        if turned > 0.5 || !runs {
            cuts.push(at);
            from = at;
            turned = 0.0;
        }
    }
    cuts.push(points.len() - 1);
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
    } else if let Some((centre, normal, radius)) = circular(points) {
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

pub(super) struct PhysicalTrace {
    faces: [usize; 2],
    points: Vec<V>,
    closed: bool,
}

fn between_carriers(first: &Implicit, second: &Implicit) -> bool {
    matches!(first, Implicit::Torus { .. })
        || matches!(second, Implicit::Torus { .. })
        || (!matches!(first, Implicit::Plane { .. }) && !matches!(second, Implicit::Plane { .. }))
}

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
    if !operand.edges[edge].chart_only && side.abs() < FLATTEST * norm(into) {
        return None;
    }
    Some(if side > 0.0 {
        shared
    } else {
        mul(shared, -1.0)
    })
}

pub(super) fn physical_traces(
    operands: [&Operand; 2],
    crossings: &[PhysicalCrossing],
    settings: &Settings,
    dec: &mut Decider,
) -> Result<Vec<PhysicalTrace>, Refusal> {
    let mut pairs = BTreeMap::<[usize; 2], Vec<End>>::new();
    for hit in crossings {
        let (own, other) = (
            operands[hit.side as usize],
            operands[hit.side.other() as usize],
        );
        let edge = &own.edges[hit.edge];
        let second = other.faces[hit.face]
            .implicit
            .as_ref()
            .expect("a classified crossing has a surface");
        let mut seen = BTreeSet::new();
        for &(chart, ..) in &edge.uses {
            let face = own.group_of[chart];
            if !seen.insert(face) {
                continue;
            }
            let first = own.faces[face]
                .implicit
                .as_ref()
                .ok_or_else(|| fitted_face(&own.faces[face].key))?;
            if !between_carriers(first, second) {
                continue;
            }
            let inward = section_inward(own, chart, hit.edge, hit.at, hit.point, first, second)
                .ok_or_else(|| {
                    refuse(
                        "boolean.tolerant-contact",
                        format!(
                            "faces {} and {} touch at an edge crossing",
                            own.faces[face].key, other.faces[hit.face].key
                        ),
                    )
                })?;
            let mut faces = [face; 2];
            faces[hit.side.other() as usize] = hit.face;
            pairs.entry(faces).or_default().push(End {
                vertex: 0,
                point: hit.point,
                uses: [None, None],
                inward,
                used: false,
            });
        }
    }
    let mut traces = Vec::new();
    for (faces, mut ends) in pairs {
        let [first, second] =
            [0, 1].map(|i| operands[i].faces[faces[i]].implicit.as_ref().unwrap());
        for start in 0..ends.len() {
            if ends[start].used {
                continue;
            }
            ends[start].used = true;
            let walked = walk(first, second, &ends, start, false, settings, dec)?;
            ends[walked.arrived].used = true;
            traces.push(PhysicalTrace {
                faces,
                points: walked.points,
                closed: false,
            });
        }
    }
    Ok(traces)
}

pub(super) fn assemble_closed(
    operands: [&Operand; 2],
    chords: &mut Vec<Chord>,
    traces: Vec<PhysicalTrace>,
    vertices: &mut Vertices,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    for trace in traces.into_iter().filter(|trace| trace.closed) {
        let point = trace.points[0];
        if chords.iter().any(|chord| {
            [0, 1].map(|i| operands[i].group_of[chord.faces[i]]) == trace.faces
                && chord
                    .segments
                    .iter()
                    .any(|part| off_trace(&part.samples, point) <= settings.reach)
        }) {
            continue;
        }
        let mut faces = trace.faces;
        for side in 0..2 {
            let operand = operands[side];
            for &chart in operand.charts(faces[side]) {
                if operand.place(chart, point, CHART_JOIN, &settings.tolerance, dec)?
                    == Place::Inside
                {
                    faces[side] = chart;
                    break;
                }
            }
        }
        let [first, second] =
            [0, 1].map(|i| operands[i].faces[faces[i]].implicit.as_ref().unwrap());
        let vertex = vertices.add(point);
        let (chain, segments) = shaped(
            first,
            second,
            &trace.points,
            [vertex, vertex],
            settings.fit(operands, faces),
            vertices,
            dec,
        )?;
        chords.push(Chord {
            faces,
            chain,
            segments,
            ends: None,
            ruling: None,
        });
    }
    Ok(())
}

/// Adds the curves two faces share that cross no edge of either body: a
/// closed curve inside both faces, such as the outline a shallow cut leaves in a round.
///
/// A plane meets a plane or a cylinder in lines and in curves that
/// go round the cylinder, and those cross the edges of a face.
/// Every other pair of faces whose boxes meet is searched: the box they
/// share is halved, and a cell is dropped when its middle is farther from
/// one of the two surfaces than the cell reaches. For a cell that is left,
/// the point of both surfaces next to its middle is read. The cell is
/// dropped when that point is outside one of the faces by more than the
/// cell reaches, and, once the cell is small, when the point is on a curve
/// already found. A point inside both faces that is on no curve found is on
/// a closed one, which is walked from there.
pub(super) fn unseen(
    operands: [&Operand; 2],
    traces: &mut Vec<PhysicalTrace>,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let [target, tool] = operands;
    for face in target.physical_faces() {
        let target_face = &target.faces[face];
        let a = target.physical_bounds(face);
        for tool_index in tool.physical_faces() {
            let tool_face = &tool.faces[tool_index];
            let b = tool.physical_bounds(tool_index);
            dec.charge_work(1)?;
            if boxes_apart(&a, &b) {
                continue;
            }
            let (Some(first), Some(second)) = (&target_face.implicit, &tool_face.implicit) else {
                return Err(fitted_face(if target_face.implicit.is_none() {
                    &target_face.key
                } else {
                    &tool_face.key
                }));
            };
            if !between_carriers(first, second) {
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
                && cross(*axis, *other_axis) == [0.0; 3]
                && ((radius - other_radius).abs()
                    > norm(cross(sub(*origin, *other_origin), *axis)) + settings.floor
                    || spans_apart(
                        axial_span(target, face, *origin, *axis),
                        axial_span(tool, tool_index, *origin, *axis),
                        settings.floor,
                    ))
            {
                continue;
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
            while let Some((centre, half)) = pending.pop() {
                dec.charge_work(1)?;
                let reach = norm(half);
                if first.signed(centre).abs() > reach + margin
                    || second.signed(centre).abs() > reach + margin
                {
                    continue;
                }
                let near = onto(first, second, centre)
                    .filter(|point| distance(*point, centre) <= 3.0 * reach);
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
                                let heading = along(first, second, point).ok_or_else(|| {
                                    refuse(
                                        "boolean.tolerant-contact",
                                        format!(
                                            "faces {} and {} touch without crossing",
                                            target_face.key, tool_face.key
                                        ),
                                    )
                                })?;
                                let end = |inward: V, used: bool| End {
                                    vertex: 0,
                                    point,
                                    uses: [None, None],
                                    inward,
                                    used,
                                };
                                let ends = [end(heading, true), end(mul(heading, -1.0), false)];
                                let walked = walk(first, second, &ends, 0, true, settings, dec)?;
                                let closed = || {
                                    refuse(
                                        "boolean.tolerant-section",
                                        format!(
                                            "a closed curve that faces {} and {} share has no shape",
                                            target_face.key, tool_face.key
                                        ),
                                    )
                                };
                                let mut points =
                                    filled(first, second, walked.points).ok_or_else(closed)?;
                                let last = points.len() - 1;
                                points[last] = points[0];
                                traces.push(PhysicalTrace {
                                    faces: [face, tool_index],
                                    points,
                                    closed: true,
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

fn chart_for_section(
    operand: &Operand,
    edge: usize,
    at: f64,
    point: V,
    inward: V,
    first: &Implicit,
    second: &Implicit,
) -> Option<(usize, usize, usize, bool)> {
    let ruling = &operand.edges[edge];
    let tangent = ruling.path.tangent(at, ruling.range);
    let shared = !matches!(second, Implicit::Torus { .. })
        && ruling
            .range
            .iter()
            .all(|t| second.signed(ruling.path.point(*t)).abs() <= CHART_JOIN)
        && norm(cross(inward, tangent)) <= CHART_JOIN * norm(tangent);
    if shared {
        return ruling
            .uses
            .iter()
            .min()
            .map(|&(face, row, slot)| (face, row, slot, true));
    }
    let direction =
        onto(first, second, add(point, mul(inward, 1e-4))).map_or(inward, |p| sub(p, point));
    ruling.uses.iter().find_map(|&(face, row, slot)| {
        operand
            .inward(face, edge, point, at)
            .filter(|inside| dot(direction, *inside) > 0.0)
            .map(|_| (face, row, slot, false))
    })
}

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

/// The curves the two bodies' faces share, each from one crossing to
/// another.
pub(super) fn chords(
    operands: [&Operand; 2],
    crossings: &[Crossing],
    vertices: &mut Vertices,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<Vec<Chord>, Refusal> {
    // The ends of every pair of faces: one for each use, on its own body's
    // face, of an edge that goes through the other body's face.
    let mut pairs = BTreeMap::<_, Vec<End>>::new();
    for crossing in crossings {
        let own = operands[crossing.side as usize];
        let other = operands[1 - crossing.side as usize];
        let edge = &own.edges[crossing.edge];
        let point = vertices.points[crossing.vertex];
        for (face, boundary, place) in &edge.uses {
            dec.charge_work(1)?;
            let implicit = |operand: &Operand, face: usize| {
                operand.faces[face]
                    .implicit
                    .clone()
                    .ok_or_else(|| fitted_face(&operand.faces[face].key))
            };
            let (first, second) = (implicit(own, *face)?, implicit(other, crossing.face)?);
            let touching = || {
                refuse(
                    "boolean.tolerant-contact",
                    format!(
                        "faces {} and {} touch where edge {} goes through",
                        own.faces[*face].key, other.faces[crossing.face].key, edge.key
                    ),
                )
            };
            let inward = section_inward(
                own,
                *face,
                crossing.edge,
                crossing.at,
                point,
                &first,
                &second,
            )
            .ok_or_else(touching)?;
            let mut uses = [None, None];
            let mut own_face = *face;
            let mut other_face = crossing.face;
            let mut ruling = None;
            let end = edge
                .ends
                .into_iter()
                .find(|&end| vertices.of(crossing.side, end) == crossing.vertex);
            if let Some(end) = end {
                if let Some((chart, at)) = own.chart_edge(own_face, point, CHART_JOIN) {
                    let (on, _, _, shared) =
                        chart_for_section(own, chart, at, point, inward, &first, &second)
                            .ok_or_else(touching)?;
                    own_face = on;
                    if shared {
                        ruling = Some((crossing.side, chart));
                    }
                }
                uses[crossing.side as usize] = incoming(own, own_face, end);
            } else {
                uses[crossing.side as usize] = Some((*boundary, *place));
            }
            if let Some((chart, at)) = crossing.chart {
                let (on, row, slot, shared) =
                    chart_for_section(other, chart, at, point, inward, &second, &first)
                        .ok_or_else(touching)?;
                other_face = on;
                if shared {
                    ruling = Some((crossing.side.other(), chart));
                } else {
                    uses[crossing.side.other() as usize] = Some((row, slot));
                }
            }
            let pair = match crossing.side {
                Side::Target => (own_face, other_face, ruling),
                Side::Tool => (other_face, own_face, ruling),
            };
            pairs.entry(pair).or_default().push(End {
                vertex: crossing.vertex,
                point,
                uses,
                inward,
                used: false,
            });
        }
    }
    let mut found = Vec::new();
    for ((target_face, tool_face, ruling), mut ends) in pairs {
        dec.charge_work(ends.len() as u64)?;
        let first = operands[0].faces[target_face]
            .implicit
            .clone()
            .expect("checked with the ends");
        let second = operands[1].faces[tool_face]
            .implicit
            .clone()
            .expect("checked with the ends");
        let odd = || {
            refuse(
                "boolean.tolerant-section",
                format!(
                    "the crossings of faces {} and {} do not pair into shared curves",
                    operands[0].faces[target_face].key, operands[1].faces[tool_face].key
                ),
            )
        };
        if ends.len() % 2 != 0 {
            return Err(odd());
        }
        for start in 0..ends.len() {
            if ends[start].used {
                continue;
            }
            ends[start].used = true;
            let walked = walk(&first, &second, &ends, start, false, settings, dec)?;
            ends[walked.arrived].used = true;
            let (from, to) = (&ends[start], &ends[walked.arrived]);
            let (from_vertex, to_vertex) = (from.vertex, to.vertex);
            let chord_ends = [from.uses, to.uses];
            let points = filled(&first, &second, walked.points).ok_or_else(odd)?;
            let (chain, segments) = shaped(
                &first,
                &second,
                &points,
                [from_vertex, to_vertex],
                settings.fit(operands, [target_face, tool_face]),
                vertices,
                dec,
            )?;
            found.push(Chord {
                faces: [target_face, tool_face],
                chain,
                segments,
                ends: Some(chord_ends),
                ruling,
            });
        }
    }
    Ok(found)
}
