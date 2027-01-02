// SPDX-FileCopyrightText: Copyright (c) 2026 NVIDIA CORPORATION & AFFILIATES.
// SPDX-License-Identifier: Apache-2.0
// Modified for Catallax: immutable exact source data, explicit rectangle stack,
// caller-owned work/cancellation and vertex limits, existing interval evaluator,
// shared STEP edge samples, and PreviewMesh only. No geometric proof is claimed.
// Rectangle subdivision adapted from rust-brep
// crates/kernel/src/tess_subdivide_mesh.rs, ST_TessSubdivideSrf,
// commit 4c83df59d777ccfcb14f441b1c8d984d1b5d93ab.
//! How a face is filled with triangles on the chart of its surface, for every
//! approximate drawing. Nothing here is proved.

use super::{
    chart::SAME_MM,
    crease::Crease,
    region::OUT_OF_STEP,
    sides::Shared,
    swap::{Corner, Piece, swap_sides},
    untie::Untied,
};
use crate::{PreviewFace, PreviewMesh, PreviewOptions, Triangle, chart};
use catallax_numbers::{Decider, Rational, Refusal};
use spade::{
    CdtEdge, ConstrainedDelaunayTriangulation, HasPosition, Point2, PositionInTriangulation,
    Triangulation,
    handles::{
        DirectedEdgeHandle, FaceHandle, FixedFaceHandle, FixedVertexHandle, InnerTag, VertexHandle,
    },
};
use std::collections::{BTreeMap, HashSet};

type P = [f64; 3];
type Uv = [f64; 2];

fn failure(detail: impl Into<String>) -> Refusal {
    Refusal::new("mesh.import-preview-unresolved", detail)
}
pub(super) fn dot(a: P, b: P) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}
pub(super) fn sub(a: P, b: P) -> P {
    std::array::from_fn(|i| a[i] - b[i])
}
pub(super) fn cross(a: P, b: P) -> P {
    std::array::from_fn(|i| a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3])
}
pub(super) fn norm(a: P) -> f64 {
    dot(a, a).sqrt()
}

pub(super) fn push<F, E>(
    mesh: &mut PreviewMesh<F, E>,
    p: P,
    options: &PreviewOptions,
) -> Result<usize, Refusal> {
    if mesh.positions.len() >= options.max_vertices {
        return Err(Refusal::new(
            "mesh.preview-resource-limit",
            "import preview reached max_vertices",
        ));
    }
    if !p.iter().all(|x| x.is_finite()) {
        return Err(failure("nonfinite preview sample"));
    }
    let index = mesh.positions.len();
    mesh.positions.push(p);
    Ok(index)
}

/// Takes the spike off each end of an edge that runs past its own end and turns back to
/// it, where that is thinner than the chord `target`.
///
/// A fitted edge can do so. The sampler puts points on such a spike, since the edge
/// turns by half a turn at its tip. It shows nothing, as both faces of the edge have it,
/// but where the end is a pole every pass goes round the pole, and the boundary no
/// longer has the face on one side. How long it is does not matter, as long as the edge
/// goes on much further: the way back lies on the way out, as closely as anything is
/// drawn. `at` gives the place of a sample.
pub(super) fn without_spikes<T>(row: &mut Vec<T>, at: impl Fn(&T) -> P, target: f64) {
    for back in [false, true] {
        if back {
            row.reverse();
        }
        let points: Vec<P> = row.iter().map(&at).collect();
        if let Some(last) = spike(&points, target) {
            row.drain(1..=last);
        }
        if back {
            row.reverse();
        }
    }
}

/// The last point of the spike that a line starts with, if it does. The line then passes
/// its own first point again on the way to the next.
fn spike(points: &[P], target: f64) -> Option<usize> {
    /// How many times further than its spike the line goes.
    const FURTHER: f64 = 4.0;
    let own = points[0];
    let away: Vec<f64> = points.iter().map(|point| norm(sub(*point, own))).collect();
    let far = away.iter().fold(0.0f64, |far, away| far.max(*away));
    let last = (1..points.len() - 1)
        .take_while(|i| away[*i] * FURTHER <= far)
        .filter(|i| away[i + 1] > target && off_chord(own, [points[*i], points[i + 1]]) <= target)
        .last()?;
    let goal = points[last + 1];
    let digits = 1e-14 * (1.0 + norm(own));
    // Within a third of a half turn of the way on.
    let straight = points[..=last].windows(2).all(|pair| {
        let gained = norm(sub(pair[0], goal)) - norm(sub(pair[1], goal));
        gained > 0.5 * norm(sub(pair[1], pair[0])) + digits
    });
    if straight {
        return None;
    }
    // Each of its two ways lies along the other.
    let tip = (0..=last).max_by(|a, b| away[*a].total_cmp(&away[*b]))?;
    let along = |way: &[P], other: &[P]| {
        way.iter().all(|point| {
            let mut chords = other.windows(2);
            chords.any(|chord| off_chord(*point, [chord[0], chord[1]]) <= target)
        })
    };
    let (out, home) = (&points[..=tip], &points[tip..=last + 1]);
    (along(out, home) && along(&home[..home.len() - 1], out)).then_some(last)
}

#[derive(Clone, Copy)]
pub(super) struct Node {
    pub(super) uv: Uv,
    pub(super) mesh: usize,
}
impl HasPosition for Node {
    type Scalar = f64;
    fn position(&self) -> Point2<f64> {
        Point2::new(self.uv[0], self.uv[1])
    }
}
/// The chords of a face's boundaries, each of which ends where it began.
pub(super) fn chords(loops: &[Vec<Node>]) -> impl Iterator<Item = [Node; 2]> + '_ {
    loops.iter().flat_map(|nodes| {
        let next = nodes.iter().cycle().skip(1);
        nodes.iter().zip(next).map(|(from, to)| [*from, *to])
    })
}

/// The points of a face that are a line of its chart, each with the axis that the line
/// runs along and its ends: every place on the line is that one point.
struct Poles(BTreeMap<usize, (usize, [f64; 2])>);

impl Poles {
    fn of(loops: &[Vec<Node>]) -> Self {
        let mut poles = BTreeMap::new();
        for [from, to] in chords(loops).filter(|pair| pair[0].mesh == pair[1].mesh) {
            let apart = [0, 1].map(|axis| (from.uv[axis] - to.uv[axis]).abs());
            let axis = usize::from(apart[1] > apart[0]);
            if apart[axis] > 0.0 {
                let ends = [from.uv[axis], to.uv[axis]];
                let (_, line) = poles.entry(from.mesh).or_insert((axis, ends));
                *line = [
                    line[0].min(ends[0]).min(ends[1]),
                    line[1].max(ends[0]).max(ends[1]),
                ];
            }
        }
        Self(poles)
    }

    fn contains(&self, point: usize) -> bool {
        self.0.contains_key(&point)
    }

    /// The middle of the way between two points of the face, each with its place. The
    /// way to a pole goes straight there, on the line that the other end is on, or as
    /// near to it as the pole comes.
    fn halfway(&self, ends: [(usize, Uv); 2]) -> Uv {
        let [a, b] = ends.map(|(_, uv)| uv);
        let mut uv: Uv = std::array::from_fn(|axis| a[axis] * 0.5 + b[axis] * 0.5);
        let (pole, other) = match ends.map(|(point, _)| self.0.get(&point)) {
            [Some(pole), None] => (pole, b),
            [None, Some(pole)] => (pole, a),
            _ => return uv,
        };
        let (axis, [low, high]) = *pole;
        uv[axis] = other[axis] * 0.5 + other[axis].clamp(low, high) * 0.5;
        uv
    }

    /// The places of a triangle's corners, with that of a pole on the line halfway
    /// between the other two.
    fn between(&self, nodes: [Node; 3]) -> [Uv; 3] {
        let mut places = nodes.map(|node| node.uv);
        let poles = nodes.map(|node| self.0.get(&node.mesh));
        for i in 0..3 {
            let [j, k] = [(i + 1) % 3, (i + 2) % 3];
            if let (Some(&(axis, [low, high])), None, None) = (poles[i], poles[j], poles[k]) {
                let middle = nodes[j].uv[axis] * 0.5 + nodes[k].uv[axis] * 0.5;
                places[i][axis] = middle.clamp(low, high);
            }
        }
        places
    }
}

/// A face's triangulation. Its constraints bound the face, being trims, or run across
/// it along a [`Crease`]. Each side knows whether it is a trim.
pub(super) type Cdt = ConstrainedDelaunayTriangulation<Node, (), bool>;
pub(super) type Side<'a> = DirectedEdgeHandle<'a, Node, (), CdtEdge<bool>, ()>;

/// Whether a side is a trim of the face.
pub(super) fn on_trim(side: &Side<'_>) -> bool {
    let side = side.as_undirected();
    let side = side.data();
    side.is_constraint_edge() && *side.data()
}

/// Makes the way between two points a trim, or finds it one. False where another is
/// across it or a point on it.
pub(super) fn bound(cdt: &mut Cdt, [a, b]: [FixedVertexHandle; 2]) -> bool {
    if a == b {
        return false;
    }
    if cdt.can_add_constraint(a, b) {
        cdt.add_constraint(a, b);
    }
    let side = cdt.get_edge_from_neighbors(a, b);
    let Some(side) = side.filter(|side| side.is_constraint_edge()) else {
        return false;
    };
    let side = side.fix().as_undirected();
    *cdt.undirected_edge_data_mut(side).data_mut() = true;
    true
}

pub(super) fn inside(uv: Uv, loops: &[Vec<Node>]) -> bool {
    let mut inside = false;
    for lp in loops {
        for i in 0..lp.len() {
            inside ^= crosses(uv, [lp[i].uv, lp[(i + 1) % lp.len()].uv]);
        }
    }
    inside
}

/// Trim chords by the rows of the chart they cross, so that [`inside`] reads
/// only those near a point's own height.
struct Crossings {
    low: f64,
    scale: f64,
    rows: Vec<Vec<[Uv; 2]>>,
}
impl Crossings {
    fn of(loops: &[Vec<Node>]) -> Self {
        let heights = || loops.iter().flatten().map(|node| node.uv[1]);
        let low = heights().fold(f64::INFINITY, f64::min);
        let high = heights().fold(f64::NEG_INFINITY, f64::max);
        let count = heights().count().clamp(1, 256);
        let mut crossings = Self {
            low,
            scale: count as f64 / (high - low),
            rows: vec![Vec::new(); count],
        };
        for ring in loops {
            for i in 0..ring.len() {
                let [a, b] = [ring[i].uv, ring[(i + 1) % ring.len()].uv];
                let rows = crossings.row(a[1].min(b[1]))..=crossings.row(a[1].max(b[1]));
                for row in rows {
                    crossings.rows[row].push([a, b]);
                }
            }
        }
        crossings
    }
    fn row(&self, height: f64) -> usize {
        // Rounds the same way for a point as for the chords beside it.
        (((height - self.low) * self.scale) as usize).min(self.rows.len() - 1)
    }
    /// What [`inside`] answers.
    fn inside(&self, uv: Uv) -> bool {
        self.rows[self.row(uv[1])]
            .iter()
            .filter(|chord| crosses(uv, **chord))
            .count()
            % 2
            == 1
    }
}

/// Whether a chord crosses the ray from a point along the first parameter.
fn crosses(uv: Uv, [a, b]: [Uv; 2]) -> bool {
    (a[1] > uv[1]) != (b[1] > uv[1])
        && uv[0] < a[0] + (uv[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
}

pub(super) fn insert(
    cdt: &mut Cdt,
    node: Node,
) -> Result<spade::handles::FixedVertexHandle, Refusal> {
    match cdt.locate(node.position()) {
        PositionInTriangulation::OnVertex(handle) => {
            return if cdt.vertex(handle).data().mesh == node.mesh {
                Ok(handle)
            } else {
                Err(failure(
                    "distinct source trim vertices share a chart position",
                ))
            };
        }
        PositionInTriangulation::OnEdge(edge) if cdt.directed_edge(edge).is_constraint_edge() => {
            return Err(failure(
                "source trim vertex would split an existing constraint",
            ));
        }
        _ => {}
    }
    cdt.insert(node)
        .map_err(|e| failure(format!("source chart triangulation at {:?}: {e}", node.uv)))
}

/// A point added to a face.
struct Seed {
    vertex: FixedVertexHandle,
    /// The place of the triangle it fell in.
    within: Option<usize>,
    /// Whether the only triangles changed are those that now end on it.
    alone: bool,
}

/// The part of the chord target that a trim's chords may miss their trim by. A point of
/// the face that is no further from such a chord can be on the trim itself. The triangle
/// between the two then lies along the trim, across the face, and shows nothing.
const ON_TRIM: f64 = 1.0 / 8.0;

/// Adds a point to the face, and joins it along the creases it is on. None where a
/// point is there, or a trim no further away than `clear`.
fn seed<F, E>(
    (cdt, creases): (&mut Cdt, &mut [Crease]),
    (uv, position): (Uv, P),
    clear: f64,
    mesh: &mut PreviewMesh<F, E>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Option<Seed>, Refusal> {
    dec.charge_traversal(1)?;
    // Ray parity alone does not distinguish trim boundaries from the interior.
    // Face-local samples must neither replace shared nodes nor split trims.
    let within = match cdt.locate(Point2::new(uv[0], uv[1])) {
        PositionInTriangulation::OnVertex(_) => return Ok(None),
        PositionInTriangulation::OnEdge(edge) => {
            let side = cdt.directed_edge(edge);
            if on_trim(&side) {
                return Ok(None);
            }
            let faces = [side, side.rev()].map(|side| side.face().as_inner());
            faces.into_iter().flatten().next()
        }
        PositionInTriangulation::OnFace(face) => Some(cdt.face(face)),
        _ => None,
    };
    if clear > 0.0
        && let Some(face) = within
        && face
            .adjacent_edges()
            .iter()
            .filter(|side| on_trim(side))
            .any(|side| {
                let ends = side.vertices().map(|end| mesh.positions[end.data().mesh]);
                off_chord(position, ends) <= clear
            })
    {
        return Ok(None);
    }
    let within = within.map(|face| face.index());
    let index = push(mesh, position, options)?;
    let vertex = cdt
        .insert(Node { uv, mesh: index })
        .map_err(|e| failure(format!("source chart triangulation at {uv:?}: {e}")))?;
    let mut alone = true;
    for crease in creases {
        alone &= crease.take(vertex, cdt);
    }
    Ok(Some(Seed {
        vertex,
        within,
        alone,
    }))
}

pub(super) trait SurfaceSamples {
    /// How far a side may run along each axis. Round a full turn, two points
    /// joined both ways would be one side in space for two in the chart.
    fn reach(&self) -> Uv {
        [f64::INFINITY; 2]
    }
    /// The place of a chart's grid next to one. A triangulation is exact, and points
    /// meant to lie in one line that differ in their last digit would have triangles
    /// of no height between them, which no further point cures.
    fn on_grid(&self, uv: Uv) -> Uv {
        uv
    }
    /// The places along one axis where the surface can turn sharply, all the way
    /// across. It need not turn there.
    fn corners(&self, _axis: usize) -> Vec<f64> {
        Vec::new()
    }
    /// Those of them where the surface can break off and go on somewhere else.
    fn breaks(&self, _axis: usize) -> Vec<f64> {
        Vec::new()
    }
    /// Whether the surface between two such places is only there to fill the gap between
    /// what is on either side: the straight way from one to the other may take its
    /// place. The last is the part along the other axis that counts.
    fn bridge(&self, _axis: usize, _own: [f64; 2], _across: [f64; 2]) -> bool {
        false
    }
    /// The ends of the face that a place is on where the surface can turn sharply and go
    /// on, one bit for each. The normal there can be that of what lies beyond, which is no
    /// part of the face.
    fn sharp(&self, _uv: Uv) -> u8 {
        0
    }
    /// Where the pieces of one parameter begin and end between two values.
    fn pieces(&self, _axis: usize, range: [f64; 2]) -> Vec<f64> {
        range.to_vec()
    }
    fn position(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal>;
    fn normal(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal>;
}

/// Which places of a chart have a point. Cells that were cut in different ways come to one
/// corner by different sums, and those differ in their last digits.
struct Places {
    low: Uv,
    near: Uv,
    taken: HashSet<[i64; 2]>,
}

impl Places {
    fn of([low, high]: [Uv; 2]) -> Self {
        Self {
            low,
            near: std::array::from_fn(|i| (high[i] - low[i]) * libm::ldexp(1.0, -30)),
            taken: HashSet::new(),
        }
    }
    #[expect(clippy::cast_possible_truncation)]
    fn cell(&self, uv: Uv) -> [i64; 2] {
        std::array::from_fn(|i| ((uv[i] - self.low[i]) / self.near[i]) as i64)
    }
    fn has(&self, uv: Uv) -> bool {
        let [u, v] = self.cell(uv);
        (v - 1..=v + 1).any(|v| (u - 1..=u + 1).any(|u| self.taken.contains(&[u, v])))
    }
    fn take(&mut self, uv: Uv) {
        self.taken.insert(self.cell(uv));
    }
}

/// Seeds the inside of a face with the corners of cells flat enough for two
/// triangles each. The corners make rows and columns, which join up in
/// triangles as good as the cells are.
pub(super) fn seed_rectangles<F, E>(
    chart: &impl SurfaceSamples,
    bounds: [Uv; 2],
    loops: &[Vec<Node>],
    (cdt, creases): (&mut Cdt, &mut [Crease]),
    mesh: &mut PreviewMesh<F, E>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let target = options.chord_tolerance.to_f64_nearest();
    let trims = Crossings::of(loops);
    let mut seeded = Places::of(bounds);
    // A cell comes with those of its corners and middles that the cell it is
    // part of took.
    // No cell goes over a crease.
    let ends = [0, 1].map(|axis| {
        let across = creases.iter().filter(|crease| crease.axis == axis);
        let mut ends = vec![bounds[0][axis]];
        ends.extend(across.map(|crease| crease.at));
        ends.push(bounds[1][axis]);
        ends
    });
    let depth = u32::from(!creases.is_empty());
    let mut stack = Vec::new();
    for v in ends[1].windows(2) {
        for u in ends[0].windows(2) {
            stack.push(([[u[0], v[0]], [u[1], v[1]]], depth, [[None; 3]; 3]));
        }
    }
    while let Some(([lo, hi], depth, mut known)) = stack.pop() {
        dec.charge_traversal(1)?;
        let mid: Uv = std::array::from_fn(|i| (lo[i] + hi[i]) * 0.5);
        let ends = [lo, mid, hi];
        for (j, row) in known.iter_mut().enumerate() {
            for (i, place) in row.iter_mut().enumerate() {
                if place.is_none() {
                    *place = Some(chart.position([ends[i][0], ends[j][1]], dec)?);
                }
            }
        }
        let places = known.map(|row| row.map(|place| place.unwrap_or_default()));
        let corners = [places[0][0], places[0][2], places[2][2], places[2][0]];
        let [a, b, c, d] = corners;
        // Either diagonal may cut the cell in two triangles.
        let across = |halves: [[P; 3]; 2]| {
            let [one, other] = halves.map(|half| off_triangle(places[1][1], half));
            one.min(other)
        };
        let mut error = across([[a, b, c], [a, c, d]]).max(across([[b, c, d], [b, d, a]]));
        // How far each pair of opposite sides bows, by the axis they run along,
        // and how long it is.
        let mut bow = [0.0f64; 2];
        let mut sides = [0.0f64; 2];
        for (middle, ends, along) in [
            (places[0][1], [a, b], 0),
            (places[1][2], [b, c], 1),
            (places[2][1], [d, c], 0),
            (places[1][0], [a, d], 1),
        ] {
            bow[along] = bow[along].max(off_chord(middle, ends));
            sides[along] = sides[along].max(norm(sub(ends[1], ends[0])));
            error = error.max(bow[along]);
        }
        if error <= target {
            // The ends and the middle of a thread of whole turns are in one line.
            for (axis, ends) in [
                (0, [places[1][0], places[1][2]]),
                (1, [places[0][1], places[2][1]]),
            ] {
                let mut at = mid;
                at[axis] = lo[axis] + (hi[axis] - lo[axis]) * OUT_OF_STEP;
                bow[axis] = bow[axis].max(off_chord(chart.position(at, dec)?, ends));
                error = error.max(bow[axis]);
            }
        }
        if error <= target {
            // One cell for a whole face gets its middle where the boundary is
            // off the surface: a corner drawn off a flat face by the body's
            // tolerance then tilts only the part beside it.
            let mut whole = None;
            for node in loops.iter().flatten().filter(|_| depth == 0) {
                dec.charge_traversal(1)?;
                let foot = chart.position(node.uv, dec)?;
                if norm(sub(foot, mesh.positions[node.mesh])) > SAME_MM {
                    whole = Some((mid, places[1][1]));
                    break;
                }
            }
            let corners = [lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]]
                .into_iter()
                .zip(corners);
            for (uv, point) in corners.chain(whole) {
                let uv = chart.on_grid(uv);
                let within = |axis: usize| bounds[0][axis] < uv[axis] && uv[axis] < bounds[1][axis];
                if within(0)
                    && within(1)
                    && !seeded.has(uv)
                    && trims.inside(uv)
                    && !creases.iter().any(|crease| crease.trimmed(uv, cdt))
                {
                    seeded.take(uv);
                    seed(
                        (&mut *cdt, &mut *creases),
                        (uv, point),
                        target * ON_TRIM,
                        mesh,
                        options,
                        dec,
                    )?;
                }
            }
            continue;
        }
        // The bows along the two axes add up in the middle of a cell, so each
        // may take half the target, or what the other leaves of it. A cell is
        // cut along the axis that bows most, since cutting its length never
        // straightens an arc; one that only twists, along its longer side.
        let axis = usize::from(bow[1] > bow[0]);
        let other = bow[1 - axis];
        let arc = bow[axis] > target * 0.5;
        let axis = if arc {
            axis
        } else {
            usize::from(sides[1] > sides[0])
        };
        // The bow of a chord goes with the square of its length, once the arc
        // turns by no more than an eighth of a circle: its bow is then a tenth
        // of its chord. The pieces are a little shorter than that asks for, as
        // one just too long would be cut in two.
        let pieces = if arc && bow[axis] <= sides[axis] * 0.1 {
            let room = if other < target * 0.5 {
                target - other
            } else {
                target * 0.5
            };
            ((bow[axis] / room).sqrt() * 1.03).ceil().clamp(2.0, 4096.0)
        } else {
            2.0
        };
        let count = pieces as usize;
        // The places on each cut across the cell, of which it took those at
        // its ends and, where a cut runs through its middle, there.
        let mut cuts = Vec::with_capacity(count + 1);
        for i in 0..=count {
            let own = [0, 1, 2].into_iter().find(|own| own * count == i * 2);
            let at = own.map_or_else(
                || lo[axis] + (hi[axis] - lo[axis]) * (i as f64 / pieces),
                |own| ends[own][axis],
            );
            let mut row = [[0.0; 3]; 3];
            for (across, place) in row.iter_mut().enumerate() {
                *place = match own {
                    Some(own) if axis == 0 => places[across][own],
                    Some(own) => places[own][across],
                    None => {
                        let mut uv = ends[across];
                        uv[axis] = at;
                        chart.position(uv, dec)?
                    }
                };
            }
            cuts.push((at, row));
        }
        if depth >= 24 || cuts.windows(2).any(|pair| pair[0].0 >= pair[1].0) {
            return Err(failure("surface preview subdivision limit reached"));
        }
        for pair in cuts.windows(2).rev() {
            let [mut a, mut b] = [lo, hi];
            [a[axis], b[axis]] = [pair[0].0, pair[1].0];
            let mut part = [[None; 3]; 3];
            for (along, (_, row)) in [0, 2].into_iter().zip(pair) {
                for (across, point) in row.iter().enumerate() {
                    if axis == 0 {
                        part[across][along] = Some(*point);
                    } else {
                        part[along][across] = Some(*point);
                    }
                }
            }
            stack.push(([a, b], depth + 1, part));
        }
    }
    Ok(())
}

/// Whether a triangle's own normal is too poorly known to compare with the
/// carrier's.
///
/// Its corners are placed within the chord target. A triangle so low over its
/// longest side that moving a corner by that much tilts it past the angular
/// bound has no normal worth comparing, and inside that height nothing it
/// does can show. Such slivers line every curved trim and fill the taper
/// where two trims meet at a shallow angle, and no interior point cures them.
/// A bound of 45 degrees or more allows no triangle higher than the chord
/// target to count as one. `doubled_area` is the length of the cross product
/// of two sides.
fn sliver(doubled_area: f64, longest: f64, chord: f64, angle: Option<f64>) -> bool {
    let tilt = match angle {
        Some(angle) if angle > 0.0 && angle < std::f64::consts::FRAC_PI_4 => angle.tan(),
        _ => 1.0,
    };
    doubled_area * tilt <= chord * longest
}

/// Whether a triangle needs another point inside it.
///
/// A sample off the carrier by more than the chord target is a miss whatever
/// the triangle's size: short sides do not bound how far the carrier bulges
/// between them, so the triangle is refined until the miss is gone, or the
/// face is refused when the refinement limit comes first. A normal turned
/// past the angular bound asks for nothing finer than the chord target.
fn needs_point(off_carrier: bool, turned: bool, longest: f64, chord: f64) -> bool {
    off_carrier || (turned && longest > chord)
}

/// How far a point is from a segment.
pub(super) fn off_chord(point: P, [a, b]: [P; 2]) -> f64 {
    let along = sub(b, a);
    let length = dot(along, along);
    let t = if length > 0.0 {
        (dot(sub(point, a), along) / length).clamp(0.0, 1.0)
    } else {
        0.0
    };
    norm(sub(
        point,
        std::array::from_fn(|axis| a[axis] + t * along[axis]),
    ))
}

/// How far a point is from a triangle.
fn off_triangle(point: P, [a, b, c]: [P; 3]) -> f64 {
    let normal = cross(sub(b, a), sub(c, a));
    let within = [[a, b], [b, c], [c, a]]
        .into_iter()
        .all(|[a, b]| dot(cross(sub(b, a), sub(point, a)), normal) >= 0.0);
    if within && norm(normal) > 0.0 {
        (dot(sub(point, a), normal) / norm(normal)).abs()
    } else {
        off_chord(point, [a, b])
            .min(off_chord(point, [b, c]))
            .min(off_chord(point, [c, a]))
    }
}

/// How far the surface runs over the middle of a triangle's side, from the
/// offset of a sample at the middle of the side's parameters and the normal of
/// the two triangles that meet there.
///
/// Uneven parameters slide the sample along the surface, which is no gap. Along
/// the side it then reads the gap lower than in the middle, by the square of
/// the way. A slide that is long against the side counts in full, and one that is
/// sideways against the height of the triangle counts sideways: beside a pole it
/// could lay two triangles over each other. A triangle of no height has only that:
/// how far the sample is from the line of its side.
fn gap_over_side(offset: P, ends: [P; 2], normal: P, height: f64) -> f64 {
    let side = sub(ends[1], ends[0]);
    let across = cross(normal, side);
    let out = cross(side, across);
    let [length, wide, high] = [side, across, out].map(norm);
    if length == 0.0 {
        return norm(offset);
    }
    let along = dot(offset, side) / (length * length);
    if along.abs() > 0.25 {
        return norm(offset);
    }
    let least = 1.0 - 4.0 * along * along;
    if wide == 0.0 || high == 0.0 || dot(offset, across).abs() / wide > height * 0.25 {
        let from_line: P = std::array::from_fn(|i| offset[i] - along * side[i]);
        return norm(from_line) / least;
    }
    dot(offset, out).abs() / high / least
}

/// What a face's drawn triangles cover, against the carrier under them.
#[derive(Clone, Copy, Default)]
struct Cover {
    /// The triangles' area, by the carrier's own points at their corners. A
    /// corner drawn off the carrier is off it by the body's own tolerance,
    /// which is no gap or overlap in what the triangles cover.
    sampled: f64,
    carrier: f64,
    /// The area a chord target's miss along every triangle can account for.
    allowed: f64,
}
impl Cover {
    /// One triangle by its drawn corners, the carrier's points at the same
    /// parameters and at the middles of its sides. The four triangles those
    /// points make follow the carrier twice as closely as the one drawn. A
    /// triangle that faces away from them is folded over its neighbours, unless
    /// it is no higher than the chord target and its corners' own distance
    /// from the carrier can make it.
    fn of(drawn: [P; 3], carried: [P; 3], middles: [P; 3], chord: f64) -> Result<Self, Refusal> {
        let doubled = |[a, b, c]: [P; 3]| cross(sub(b, a), sub(c, a));
        let normal = doubled(drawn);
        let longest = (0..3)
            .map(|i| norm(sub(drawn[(i + 1) % 3], drawn[i])))
            .fold(0.0, f64::max);
        let mut facing = [0.0; 3];
        let mut carrier = 0.0;
        for part in [
            [carried[0], middles[0], middles[2]],
            [middles[0], carried[1], middles[1]],
            [middles[2], middles[1], carried[2]],
            middles,
        ] {
            let part = doubled(part);
            facing = std::array::from_fn(|i| facing[i] + part[i]);
            carrier += norm(part) * 0.5;
        }
        let off = (0..3)
            .map(|i| norm(sub(drawn[i], carried[i])))
            .fold(0.0, f64::max);
        if dot(normal, facing) < 0.0 && norm(normal) > (chord + off) * longest {
            return Err(failure("a drawn triangle is folded over the face"));
        }
        Ok(Self {
            sampled: norm(doubled(carried)) * 0.5,
            carrier,
            allowed: chord * longest,
        })
    }

    fn add(&mut self, other: Self) {
        self.sampled += other.sampled;
        self.carrier += other.carrier;
        self.allowed += other.allowed;
    }

    fn check(&self) -> Result<(), Refusal> {
        if (self.sampled - self.carrier).abs() <= self.allowed {
            Ok(())
        } else {
            Err(failure(format!(
                "the triangles cover {} mm2 where the face has {} mm2",
                self.sampled, self.carrier
            )))
        }
    }
}

pub(super) struct FaceOutput<'a, F> {
    pub name: &'a F,
    pub same_sense: bool,
    pub shared: &'a mut Shared,
    /// Where the boundary crosses itself, how it was cut.
    pub untied: Option<Untied>,
    /// The lines across the chart where the surface turns sharply, in order along
    /// each axis.
    pub creases: Vec<Crease>,
}

/// What a triangle was found to be. It stays so for as long as it stands, and
/// most outlive many rounds of refinement.
#[derive(Clone, Copy)]
enum Found {
    /// Off the face, or with no area to draw.
    Nothing,
    /// Wants a point at a place.
    Coarse(Uv),
    Drawn([usize; 3], Cover),
    /// Drawn twice, as the boundary goes round it twice.
    Twice([usize; 3], Cover),
}

const BREAKS_OFF: &str = "the surface breaks off between neighbouring points of the face";

/// How a face's triangles are judged against its chart.
struct Judge<'a, C> {
    same_sense: bool,
    chart: &'a C,
    chord: f64,
    angle: Option<f64>,
    /// The carrier's point at each node, by the node's place in the
    /// triangulation.
    carried: Vec<Option<P>>,
    /// The carrier's point halfway along each side, with the side's nodes: the
    /// triangles on both hands ask for it.
    middles: Vec<Option<([usize; 2], P)>>,
    /// Where the surface turns sharply along each axis, in order.
    folds: [Vec<f64>; 2],
    poles: Poles,
}

impl<C: SurfaceSamples> Judge<'_, C> {
    /// The carrier's point at a node.
    fn carried(
        &mut self,
        node: VertexHandle<'_, Node, (), CdtEdge<bool>, ()>,
        dec: &mut Decider,
    ) -> Result<P, Refusal> {
        let at = node.index();
        if self.carried.len() <= at {
            self.carried.resize(at + 1, None);
        }
        Ok(match self.carried[at] {
            Some(point) => point,
            None => *self.carried[at].insert(self.chart.position(node.data().uv, dec)?),
        })
    }

    fn middle(
        &mut self,
        side: DirectedEdgeHandle<'_, Node, (), CdtEdge<bool>, ()>,
        dec: &mut Decider,
    ) -> Result<P, Refusal> {
        let ends = [side.from(), side.to()];
        let uv = self
            .poles
            .halfway(ends.map(|end| (end.data().mesh, end.data().uv)));
        let [a, b] = ends.map(|end| end.index());
        let key = [a.min(b), a.max(b)];
        let at = side.as_undirected().index();
        if self.middles.len() <= at {
            self.middles.resize(at + 1, None);
        }
        if let Some((known, point)) = self.middles[at]
            && known == key
        {
            return Ok(point);
        }
        let point = self.chart.position(uv, dec)?;
        self.middles[at] = Some((key, point));
        Ok(point)
    }

    /// The middle of the way a crease takes over a triangle that lies across it, for
    /// the deepest such crease. A corner cut off that is no deeper than half the
    /// target can show nothing: a trim along a crease wavers over it by its rounding.
    fn fold(&self, uv: [Uv; 3], p: [P; 3]) -> Option<Uv> {
        let mut deepest: Option<(f64, Uv)> = None;
        for (axis, folds) in self.folds.iter().enumerate() {
            let x = uv.map(|uv| uv[axis]);
            let low = x.into_iter().fold(f64::INFINITY, f64::min);
            let high = x.into_iter().fold(f64::NEG_INFINITY, f64::max);
            let first = folds.partition_point(|at| *at <= low);
            for &at in folds[first..].iter().take_while(|at| **at < high) {
                // How far the triangle reaches on either side.
                let mut deep = [0.0f64; 2];
                // Where the crease comes in and goes out: at a corner or on a side.
                let mut met = Vec::with_capacity(2);
                for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                    let [from, to] = [x[i] - at, x[j] - at];
                    if from == 0.0 {
                        met.push((uv[i], p[i]));
                    }
                    if from != 0.0 && to != 0.0 && (from < 0.0) != (to < 0.0) {
                        let part = from / (from - to);
                        let length = norm(sub(p[j], p[i]));
                        let [near, far] = [usize::from(from > 0.0), usize::from(to > 0.0)];
                        deep[near] = deep[near].max(part * length);
                        deep[far] = deep[far].max((1.0 - part) * length);
                        met.push((
                            std::array::from_fn(|k| uv[i][k] + part * (uv[j][k] - uv[i][k])),
                            std::array::from_fn(|k| p[i][k] + part * (p[j][k] - p[i][k])),
                        ));
                    }
                }
                let [(a, enters), (b, leaves)] = met[..] else {
                    continue;
                };
                let depth = deep[0].min(deep[1]);
                if depth > self.chord * 0.5
                    && norm(sub(leaves, enters)) > self.chord * 0.01
                    && deepest.is_none_or(|(known, _)| depth > known)
                {
                    let mut middle: Uv = std::array::from_fn(|k| a[k] * 0.5 + b[k] * 0.5);
                    middle[axis] = at;
                    deepest = Some((depth, middle));
                }
            }
        }
        deepest.map(|(_, middle)| middle)
    }

    fn find<F, E>(
        &mut self,
        triangle: FaceHandle<'_, InnerTag, Node, (), CdtEdge<bool>, ()>,
        mesh: &PreviewMesh<F, E>,
        dec: &mut Decider,
    ) -> Result<Found, Refusal> {
        let (chart, chord, angle) = (self.chart, self.chord, self.angle);
        let handles = triangle.vertices();
        let nodes = handles.map(|v| *v.data());
        // What runs along a pole's line has no width.
        if (0..3)
            .any(|i| nodes[i].mesh == nodes[(i + 1) % 3].mesh && self.poles.contains(nodes[i].mesh))
        {
            return Ok(Found::Nothing);
        }
        let places = self.poles.between(nodes);
        let center = middle_of(places);
        let drawn = nodes.map(|n| mesh.positions[n.mesh]);
        // The chord and angle targets are measured on the triangle of the
        // carrier's own points at the nodes' parameters: they ask how well the
        // triangulation samples the carrier. A node may lie off it by the
        // body's recorded tolerance, which no refinement removes.
        let mut p = drawn;
        for (point, handle) in p.iter_mut().zip(handles) {
            *point = self.carried(handle, dec)?;
        }
        let normal = cross(sub(p[1], p[0]), sub(p[2], p[0]));
        let longest = (0..3)
            .map(|i| norm(sub(p[(i + 1) % 3], p[i])))
            .fold(0.0, f64::max);
        let thin = sliver(norm(normal), longest, chord, angle);
        // A side on a trim is a chord of the trim's own polyline, placed
        // by the edge sampler within an eighth of the chord target and
        // shared with the face across the edge. The carrier at the middle
        // of that side's parameters is not on the trim, and where the
        // trim bends in the parameter plane it is not on the face either,
        // so it measures nothing the triangle shows.
        let sides = triangle.adjacent_edges();
        let mut off_carrier = false;
        let mut turned = false;
        let mut worst = (0.0, center);
        let mut wide = None;
        let creased = self.folds.iter().any(|folds| !folds.is_empty());
        let fold = self.fold(places, p);
        if let Some(uv) = fold {
            off_carrier |= off_triangle(chart.position(uv, dec)?, p) > chord;
        }
        for (sample, weights) in [
            [0.5, 0.5, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
            [1.0 / 3.0; 3],
        ]
        .into_iter()
        .enumerate()
        {
            if sides.get(sample).is_some_and(on_trim) {
                continue;
            }
            let uv: Uv = if sample < 3 {
                let ends = [nodes[sample], nodes[(sample + 1) % 3]];
                self.poles.halfway(ends.map(|node| (node.mesh, node.uv)))
            } else {
                center
            };
            let linear = std::array::from_fn(|i| (0..3).map(|j| weights[j] * p[j][i]).sum());
            if sample < 3 {
                let ends = [nodes[sample], nodes[(sample + 1) % 3]];
                let [a, b] = ends.map(|node| node.uv);
                let reach = chart.reach();
                let to_pole = ends.iter().any(|node| self.poles.contains(node.mesh));
                if !to_pole && (0..2).any(|i| (a[i] - b[i]).abs() > reach[i]) {
                    wide = Some(uv);
                }
            }
            let actual = match sides.get(sample) {
                Some(side) => self.middle(*side, dec)?,
                None => chart.position(uv, dec)?,
            };
            // On a crease the surface has a normal on either hand, and this is the
            // triangle's own.
            let within: Uv = if creased && sample < 3 {
                std::array::from_fn(|i| uv[i] + (center[i] - uv[i]) / 1024.0)
            } else {
                uv
            };
            let on_crease = sides
                .get(sample)
                .is_some_and(|side| side.is_constraint_edge());
            if on_crease {
                let gap = norm(sub(chart.position(within, dec)?, actual));
                if gap > chord && gap > longest / 64.0 {
                    return Err(failure(BREAKS_OFF));
                }
            }
            let mut miss = norm(sub(actual, linear));
            if miss > chord {
                miss = match sides.get(sample) {
                    Some(side) => {
                        let mut out = normal;
                        if let Some(beside) = side.rev().face().as_inner() {
                            let mut q = [[0.0; 3]; 3];
                            for (corner, node) in q.iter_mut().zip(beside.vertices()) {
                                *corner = self.carried(node, dec)?;
                            }
                            let beside = cross(sub(q[1], q[0]), sub(q[2], q[0]));
                            out = std::array::from_fn(|i| normal[i] + beside[i]);
                        }
                        let ends = [p[sample], p[(sample + 1) % 3]];
                        // Two triangles that meet at an angle have no one way out
                        // between them.
                        let height = if on_crease {
                            0.0
                        } else {
                            norm(normal) / longest
                        };
                        gap_over_side(sub(actual, linear), ends, out, height)
                    }
                    // Short of the triangle's own size, a slid sample is still
                    // near the part it stands for.
                    None if miss <= longest * 0.25 => off_triangle(actual, p),
                    None => miss,
                };
            }
            off_carrier |= miss > chord;
            if miss > worst.0 {
                worst = (miss, uv);
            }
            if let Some(angle) = angle
                && !thin
            {
                let actual = chart.normal(within, dec)?;
                let cosine = dot(normal, actual) / (norm(normal) * norm(actual));
                turned |= !cosine.is_finite() || cosine.clamp(-1.0, 1.0).acos() > angle;
            }
        }
        if let Some(next) = wide {
            return Ok(Found::Coarse(next));
        }
        if needs_point(off_carrier, turned, longest, chord) {
            // Where a face's own nodes line up along a curve, the centre of
            // a hairline triangle between them is on that line too, and no
            // number of centres shortens its long side. The sample that
            // missed most does.
            if off_carrier && longest < chord * 0.01 {
                return Err(failure(BREAKS_OFF));
            }
            // Nothing but a point on a crease mends what lies across it.
            let missed = if off_carrier { worst.1 } else { center };
            let mut wanted = fold.unwrap_or(missed);
            // The straight way to a pole can run outside the triangle, or through one of
            // its corners, and a point there would leave the triangle as it is.
            let own = nodes.map(|node| node.uv);
            let at_pole = nodes.iter().any(|node| self.poles.contains(node.mesh));
            if at_pole && !splits(own, sides.map(|side| on_trim(&side)), wanted) {
                wanted = middle_of(own);
            }
            return Ok(Found::Coarse(wanted));
        }
        // Two nodes at one pole, or one seam point, draw nothing.
        if nodes[0].mesh == nodes[1].mesh
            || nodes[1].mesh == nodes[2].mesh
            || nodes[2].mesh == nodes[0].mesh
        {
            return Ok(Found::Nothing);
        }
        let mut middles = [[0.0; 3]; 3];
        for (i, (middle, side)) in middles.iter_mut().zip(sides).enumerate() {
            // A side on a trim is no place on the face to measure, as above.
            *middle = if on_trim(&side) {
                std::array::from_fn(|axis| (p[i][axis] + p[(i + 1) % 3][axis]) * 0.5)
            } else {
                self.middle(side, dec)?
            };
        }
        let cover = Cover::of(drawn, p, middles, chord)?;
        let vertices = facing(nodes.map(|n| n.mesh), self.same_sense);
        Ok(Found::Drawn(vertices, cover))
    }

    /// The triangles by their points, with the sides turned that lie under the surface.
    fn nearest(
        &mut self,
        cdt: &Cdt,
        triangles: &[FixedFaceHandle<InnerTag>],
        shared: &Shared,
        dec: &mut Decider,
    ) -> Result<Vec<[usize; 3]>, Refusal> {
        let creased = self.folds.iter().any(|folds| !folds.is_empty());
        let mut pieces = Vec::with_capacity(triangles.len());
        for triangle in triangles {
            let triangle = cdt.face(*triangle);
            let nodes = triangle.vertices();
            let places = self.poles.between(nodes.map(|node| *node.data()));
            let center = middle_of(places);
            let mut corners = [Corner::default(); 3];
            for (corner, (node, uv)) in corners.iter_mut().zip(nodes.into_iter().zip(places)) {
                let mesh = node.data().mesh;
                let smooth = !creased && !self.poles.contains(mesh);
                let hand = self.chart.sharp(uv);
                *corner = Corner {
                    mesh,
                    at: self.carried(node, dec)?,
                    beside: if smooth && hand == 0 {
                        uv
                    } else {
                        std::array::from_fn(|i| uv[i] + (center[i] - uv[i]) / 1024.0)
                    },
                    smooth,
                    hand,
                };
            }
            // A crease stays. A trim with the face on both sides of it is a seam, and as
            // good as any other side.
            let stays = triangle
                .adjacent_edges()
                .map(|side| side.is_constraint_edge() && !on_trim(&side));
            pieces.push(Piece { corners, stays });
        }
        swap_sides(&mut pieces, self.chart, |side| shared.has(side), dec)?;
        let mut triangles: Vec<_> = pieces
            .iter()
            .map(|piece| facing(piece.corners.map(|corner| corner.mesh), self.same_sense))
            .collect();
        triangles.sort_unstable();
        Ok(triangles)
    }

    /// A triangle that the boundary goes round backwards, where two edges of the face
    /// have changed sides: see [`super::untie`]. It is drawn facing back, and is to be
    /// no wider than what the drawing can show, across the edge that it lies on.
    fn flap<F, E>(
        &mut self,
        triangle: FaceHandle<'_, InnerTag, Node, (), CdtEdge<bool>, ()>,
        mesh: &PreviewMesh<F, E>,
        dec: &mut Decider,
    ) -> Result<Found, Refusal> {
        let nodes = triangle.vertices().map(|v| *v.data());
        let drawn = nodes.map(|n| mesh.positions[n.mesh]);
        let mut off = 0.0f64;
        for (point, handle) in drawn.iter().zip(triangle.vertices()) {
            off = off.max(norm(sub(*point, self.carried(handle, dec)?)));
        }
        let long = |i: usize| norm(sub(drawn[(i + 1) % 3], drawn[i]));
        let on_edges = (triangle.adjacent_edges().into_iter().enumerate())
            .filter(|(_, side)| on_trim(side))
            .map(|(i, _)| long(i))
            .fold(0.0, f64::max);
        let across = if on_edges > 0.0 {
            on_edges
        } else {
            (0..3).map(long).fold(0.0, f64::max)
        };
        let doubled = norm(cross(sub(drawn[1], drawn[0]), sub(drawn[2], drawn[0])));
        if doubled > (self.chord + off) * across {
            return Err(failure("the face's boundary crosses itself"));
        }
        let [a, b, c] = nodes.map(|n| n.mesh);
        if a == b || b == c || c == a {
            return Ok(Found::Nothing);
        }
        Ok(Found::Drawn(
            facing([a, b, c], !self.same_sense),
            Cover::default(),
        ))
    }
}

/// The triangles of a face that has no width as it is drawn: its boundary goes out
/// along one way and back along another that keeps to it, as a sliver along a circle
/// does. In a chart the two are often one line, with no triangle between them, and the
/// faces beside it, which go each their own way, would not meet. Each side of the
/// boundary gets one triangle across to the other way. None where the face is wider
/// than a drawing shows: each way is drawn within the chord target of its curve.
fn zipped<F, E>(
    loops: &[Vec<Node>],
    mesh: &PreviewMesh<F, E>,
    chord: f64,
) -> Option<Vec<[usize; 3]>> {
    let [ring] = loops else { return None };
    let mut points: Vec<usize> = ring.iter().map(|node| node.mesh).collect();
    points.dedup();
    if points.len() > 1 && points.first() == points.last() {
        points.pop();
    }
    let at = |i: usize| mesh.positions[points[i]];
    let far = |from: usize| {
        (0..points.len())
            .max_by(|&a, &b| norm(sub(at(a), at(from))).total_cmp(&norm(sub(at(b), at(from)))))
    };
    let start = far(0)?;
    let end = far(start)?;
    let around = |from: usize, to: usize| -> Vec<usize> {
        let count = (to + points.len() - from) % points.len();
        (0..=count).map(|k| (from + k) % points.len()).collect()
    };
    // Both from one end to the other, the second against the boundary.
    let one = around(start, end);
    let mut other = around(end, start);
    other.reverse();
    let keeps = |way: &[usize], beside: &[usize]| {
        way.iter().all(|&i| {
            beside
                .windows(2)
                .any(|pair| off_chord(at(i), [at(pair[0]), at(pair[1])]) <= 2.0 * chord)
        })
    };
    if one.len() < 2 || other.len() < 2 || !keeps(&one, &other) || !keeps(&other, &one) {
        return None;
    }
    // How far along each way a point is, as a share of the way.
    let shares = |way: &[usize]| {
        let mut gone = vec![0.0];
        for pair in way.windows(2) {
            gone.push(gone[gone.len() - 1] + norm(sub(at(pair[1]), at(pair[0]))));
        }
        let whole = gone[gone.len() - 1].max(f64::MIN_POSITIVE);
        gone.into_iter()
            .map(|gone| gone / whole)
            .collect::<Vec<_>>()
    };
    let [first, second] = [shares(&one), shares(&other)];
    let (mut i, mut j) = (0, 0);
    let mut triangles = Vec::new();
    while i + 1 < one.len() || j + 1 < other.len() {
        let along = j + 1 >= other.len() || i + 1 < one.len() && first[i + 1] <= second[j + 1];
        let corners = if along {
            i += 1;
            [one[i - 1], one[i], other[j]]
        } else {
            j += 1;
            [one[i], other[j], other[j - 1]]
        };
        let [a, b, c] = corners.map(|corner| points[corner]);
        if a != b && b != c && c != a {
            triangles.push([a, b, c]);
        }
    }
    (!triangles.is_empty()).then_some(triangles)
}

/// Whether a point at a place of a chart splits a triangle: it is in it or on a side that is
/// no trim, and not at a corner.
fn splits([a, b, c]: [Uv; 3], trims: [bool; 3], at: Uv) -> bool {
    const NEAR: f64 = 1.0 / 64.0;
    let doubled =
        |[a, b, c]: [Uv; 3]| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    let whole = doubled([a, b, c]);
    let over = [[a, b, at], [b, c, at], [c, a, at]].map(|part| doubled(part) / whole);
    over.into_iter().zip(trims).all(|(over, trim)| {
        let least = if trim { NEAR } else { 0.0 };
        (least..=1.0 - NEAR).contains(&over)
    })
}

/// The centre of a triangle of a chart.
pub(super) fn middle_of(corners: [Uv; 3]) -> Uv {
    std::array::from_fn(|i| corners.iter().map(|uv| uv[i] / 3.0).sum())
}

/// A triangle of a chart by its points, facing as its face does and from its lowest
/// point on.
pub(super) fn facing(mut vertices: [usize; 3], same_sense: bool) -> [usize; 3] {
    if !same_sense {
        vertices.swap(1, 2);
    }
    let first = (0..3).min_by_key(|&i| vertices[i]).unwrap_or(0);
    vertices.rotate_left(first);
    vertices
}

pub(super) fn finish_face<F: Clone, E>(
    mut output: FaceOutput<'_, F>,
    chart: &impl SurfaceSamples,
    mut cdt: Cdt,
    loops: &[Vec<Node>],
    mesh: &mut PreviewMesh<F, E>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let start = mesh.triangles.len();
    let mut judge = Judge {
        same_sense: output.same_sense,
        chart,
        chord: options.chord_tolerance.to_f64_nearest(),
        angle: options
            .angular_deviation
            .as_ref()
            .map(Rational::to_f64_nearest),
        carried: Vec::new(),
        middles: Vec::new(),
        folds: [0, 1].map(|axis| {
            let across = output.creases.iter().filter(|crease| crease.axis == axis);
            across.map(|crease| crease.at).collect()
        }),
        poles: Poles::of(loops),
    };
    // Each round adds a point or is the last. A long strip takes many, as the points
    // that one asks for spread along it. So a round looks at no triangle but those
    // the last one made: what was found of the others stands.
    let mut filling = Filling::default();
    loop {
        filling.look(&cdt, &mut judge, (&output, loops), mesh, dec)?;
        let count = cdt.num_vertices();
        if !filling.coarse.is_empty() {
            let pending: BTreeMap<_, _> = filling
                .coarse
                .values()
                .map(|uv| (chart::key(*uv), *uv))
                .collect();
            let lines = (&mut cdt, &mut output.creases[..]);
            filling.add(pending.into_values(), chart, lines, mesh, options, dec)?;
            if cdt.num_vertices() == count {
                return Err(failure("source triangle preview refinement limit reached"));
            }
            continue;
        }
        dec.charge_traversal(cdt.num_inner_faces() as u64)?;
        let mut triangles = Vec::new();
        let mut cover = Cover::default();
        for triangle in cdt.inner_faces() {
            let (vertices, share, twice) = match filling.found[triangle.index()] {
                Some((_, Found::Drawn(vertices, share))) => (vertices, share, false),
                Some((_, Found::Twice(vertices, share))) => (vertices, share, true),
                _ => continue,
            };
            cover.add(share);
            triangles.push((vertices, Some(triangle.fix())));
            if twice {
                triangles.push((vertices, None));
            }
        }
        if triangles.is_empty() {
            let Some(zipped) = zipped(loops, mesh, judge.chord) else {
                return Err(failure("source face has no previewable interior"));
            };
            output.shared.add(&zipped);
            mesh.triangles
                .extend(zipped.into_iter().map(|vertices| Triangle {
                    vertices,
                    face: output.name.clone(),
                }));
            mesh.faces.push(PreviewFace {
                face: output.name.clone(),
                triangles: start..mesh.triangles.len(),
            });
            return Ok(());
        }
        let fill = output.untied.iter().flat_map(|untied| &untied.fill);
        triangles.extend(fill.map(|vertices| (facing(*vertices, output.same_sense), None)));
        triangles.sort_unstable_by_key(|(vertices, _)| *vertices);
        // One point in space is many in the chart along a pole's line, so
        // two triangles can end on the same three points, facing opposite
        // ways. The two draw nothing.
        let find = |own: [usize; 3]| triangles.binary_search_by_key(&own, |(known, _)| *known);
        let twins: Vec<_> = (triangles.iter().map(|(vertices, _)| *vertices))
            .filter(|&[a, b, c]| find([a, c, b]).is_ok())
            .collect();
        triangles.retain(|(vertices, _)| twins.binary_search(vertices).is_err());
        let places: Vec<_> = triangles.iter().filter_map(|(_, place)| *place).collect();
        dec.charge_traversal(places.len() as u64)?;
        let doubled = output.shared.doubled(&cdt, &places, loops);
        let lines = (&mut cdt, &mut output.creases[..]);
        filling.add(doubled, chart, lines, mesh, options, dec)?;
        if cdt.num_vertices() > count {
            continue;
        }
        cover.check()?;
        // A boundary that crosses itself has triangles that face back.
        let triangles: Vec<_> = if output.untied.is_some() {
            triangles.into_iter().map(|(own, _)| own).collect()
        } else {
            judge.nearest(&cdt, &places, output.shared, dec)?
        };
        output.shared.add(&triangles);
        mesh.triangles
            .extend(triangles.into_iter().map(|vertices| Triangle {
                vertices,
                face: output.name.clone(),
            }));
        mesh.faces.push(PreviewFace {
            face: output.name.clone(),
            triangles: start..mesh.triangles.len(),
        });
        return Ok(());
    }
}

/// What is known of a face's triangles while points are added to it, each by its
/// place in the triangulation.
///
/// A new point changes the triangles that then end on it and no other, and they lie
/// where one did before: no side of a trim is ever crossed. They take over how often
/// the boundary goes round that one.
#[derive(Default)]
struct Filling {
    /// How often the boundary goes round each triangle, or `None` before it was
    /// counted. Empty where it cannot be told from the sides.
    turns: Option<Vec<i32>>,
    /// What was found of each, with its nodes.
    found: Vec<Option<([usize; 3], Found)>>,
    /// Those that want a point, and where.
    coarse: BTreeMap<usize, Uv>,
    /// The points added since the last look.
    fresh: Vec<FixedVertexHandle>,
}

impl Filling {
    /// Judges the triangles that are new.
    fn look<C: SurfaceSamples, F, E>(
        &mut self,
        cdt: &Cdt,
        judge: &mut Judge<'_, C>,
        (output, loops): (&FaceOutput<'_, F>, &[Vec<Node>]),
        mesh: &PreviewMesh<F, E>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let fresh = std::mem::take(&mut self.fresh);
        let new: Vec<_> = if self.turns.is_none() {
            // Crossing the trims from outside tells the face apart. One that runs
            // straight in the chart carries rounding, so hairline triangles lie
            // between it and the chart's hull, and a test of their centres against
            // the trim's own coordinates picks a side at random.
            self.turns = Some(match &output.untied {
                Some(untied) => untied.turns(cdt),
                None => crate::float::trim::label_triangles(cdt, on_trim)
                    .map(|labels| {
                        labels
                            .iter()
                            .map(|at| i32::from(*at == Some(true)))
                            .collect()
                    })
                    .unwrap_or_default(),
            });
            self.coarse.clear();
            cdt.inner_faces().collect()
        } else {
            fresh
                .iter()
                .flat_map(|vertex| cdt.vertex(*vertex).out_edges())
                .filter_map(|side| side.face().as_inner())
                .collect()
        };
        self.found.resize(cdt.num_all_faces(), None);
        dec.charge_traversal(new.len() as u64)?;
        for triangle in new {
            let at = triangle.index();
            let nodes = triangle.vertices().map(|v| v.index());
            let found = match self.found[at] {
                Some((known, found)) if known == nodes => found,
                _ => {
                    dec.check_deadline()?;
                    let turns = self.turns.as_ref().and_then(|turns| turns.get(at));
                    let turns = turns.copied().unwrap_or_else(|| {
                        let center = middle_of(triangle.vertices().map(|v| v.data().uv));
                        i32::from(inside(center, loops))
                    });
                    match turns {
                        0 => Found::Nothing,
                        1 => judge.find(triangle, mesh, dec)?,
                        -1 => judge.flap(triangle, mesh, dec)?,
                        // The flap of a hole, which the face covers twice.
                        2 => match judge.flap(triangle, mesh, dec)? {
                            Found::Drawn([a, b, c], cover) => Found::Twice([a, c, b], cover),
                            found => found,
                        },
                        _ => return Err(failure("the face's boundary crosses itself")),
                    }
                }
            };
            self.found[at] = Some((nodes, found));
            if let Found::Coarse(uv) = found {
                self.coarse.insert(at, uv);
            } else {
                self.coarse.remove(&at);
            }
        }
        Ok(())
    }

    /// Adds points to the face.
    fn add<F, E>(
        &mut self,
        places: impl IntoIterator<Item = Uv>,
        chart: &impl SurfaceSamples,
        (cdt, creases): (&mut Cdt, &mut [Crease]),
        mesh: &mut PreviewMesh<F, E>,
        options: &PreviewOptions,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        for uv in places {
            let uv = chart.on_grid(uv);
            let point = chart.position(uv, dec)?;
            let lines = (&mut *cdt, &mut *creases);
            let Some(seed) = seed(lines, (uv, point), 0.0, mesh, options, dec)? else {
                continue;
            };
            self.fresh.push(seed.vertex);
            if !seed.alone {
                self.turns = None;
            }
            let Some(turns) = self.turns.as_mut().filter(|turns| !turns.is_empty()) else {
                continue;
            };
            let here = seed.within.map_or(0, |at| turns[at]);
            turns.resize(cdt.num_all_faces(), 0);
            for side in cdt.vertex(seed.vertex).out_edges() {
                if let Some(triangle) = side.face().as_inner() {
                    turns[triangle.index()] = here;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod refinement_tests {
    use super::{P, Places, gap_over_side, needs_point, sliver};

    #[test]
    fn places_apart_by_rounding_are_one() {
        let mut places = Places::of([[-8.0, 0.0], [8.0, 1.0]]);
        places.take([-7.0, 0.2]);
        for by in [0.0, 1e-13, -1e-13] {
            assert!(places.has([-7.0 + by, 0.2 - by]), "{by}");
        }
        assert!(!places.has([-7.0, 0.2 + 1e-6]) && !places.has([-7.0 + 1e-5, 0.2]));
    }

    #[test]
    fn a_sample_off_the_carrier_is_refined_however_short_the_sides() {
        // Sides of 5 um under a 10 um chord target, with the carrier 20 um off.
        assert!(needs_point(true, false, 0.005, 0.01));
        assert!(needs_point(true, true, 0.005, 0.01));
        // A turned normal alone asks for nothing finer than the chord target.
        assert!(!needs_point(false, true, 0.005, 0.01));
        assert!(needs_point(false, true, 0.02, 0.01));
        assert!(!needs_point(false, false, 5.0, 0.01));
    }

    #[test]
    fn only_a_triangle_the_chord_target_can_tilt_past_the_bound_is_a_sliver() {
        let chord = 0.01;
        // A triangle 1 mm long and `height` high has doubled area `height`.
        let fifteen = Some(15f64.to_radians());
        assert!(sliver(0.03, 1.0, chord, fifteen));
        assert!(!sliver(0.04, 1.0, chord, fifteen));
        // From 45 degrees on, and without a bound, only one no higher than
        // the chord target. A bound just past a right angle must not make
        // every triangle a sliver and so mute the normal test.
        for angle in [
            Some(std::f64::consts::FRAC_PI_4),
            Some(1.0),
            Some(1.6),
            Some(3.0),
            None,
        ] {
            assert!(sliver(0.01, 1.0, chord, angle), "{angle:?}");
            assert!(!sliver(0.011, 1.0, chord, angle), "{angle:?}");
            assert!(!sliver(1.0, 1.0, chord, angle), "{angle:?}");
        }
        // A bound that is no angle at all gives no sliver either.
        assert!(!sliver(0.5, 1.0, chord, Some(0.0)));
        assert!(!sliver(0.5, 1.0, chord, Some(f64::NAN)));
    }

    /// Uneven parameters slide a sample along the side of a triangle with no height.
    /// That is no gap, and what is off the line of the side is.
    #[test]
    fn a_slide_along_a_flat_triangle_is_no_gap() {
        let side = [[0.0; 3], [8.0, 0.0, 0.0]];
        let gap = |offset: P| gap_over_side(offset, side, [0.0; 3], 0.0);
        assert!(gap([0.3, 0.0, 0.0]) < 1e-15);
        assert!((gap([0.3, 0.02, 0.0]) - 0.02).abs() < 1e-3);
        assert!((gap([3.0, 0.0, 0.0]) - 3.0).abs() < 1e-15);
    }
}
