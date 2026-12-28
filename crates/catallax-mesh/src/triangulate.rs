use std::{
    cmp::Ordering,
    collections::{BTreeMap, BTreeSet, VecDeque},
};

use catallax_numbers::{
    Answer, Answered, Ball, Decider, Interval, Outcome, Rational, Real, RealPoly, Refusal,
    StrictSign,
};
use catallax_shapes::{
    Curve, Sphere, SplineSupport, Surface, Vector3, tessellation::checked_triangle_bound,
};
use catallax_topology::{BodyId, EdgeId, FaceId, Loop, Model, Sense};
use spade::{
    ConstrainedDelaunayTriangulation, HasPosition, HierarchyHintGenerator, Point2,
    PositionInTriangulation, Triangulation, handles::FixedVertexHandle,
};

use crate::{
    FaceLevel, FaceMesh, Mesh, MeshOptions, Triangle,
    assembly::{Assembly, FaceDraft, FaceResult, FaceVariant, Positions},
    chart::{
        self, Chart, CollarBridge, FixedTrim, NormalProof, SplineChart, Uv, align, chord_bound, key,
    },
    edges::{self, Boundaries},
    failure,
    trims::{self, Wishes},
};

mod band_index;
use band_index::{Index, Points, Segment as PlacedSegment};

/// Refinement rounds that insert a failing facet's centroid.
const CENTROID_ROUNDS: usize = 48;
/// Further rounds that split a failing facet's longest free edge instead.
const SPLIT_ROUNDS: usize = 48;
/// Longitudes this close, in turns, are one column that rounding has parted.
const SAME_COLUMN: f64 = 16.0 / 281_474_976_710_656.0;

#[derive(Clone, Copy)]
struct Node {
    uv: Point2<f64>,
    // Where the triangulation sees this node. See `FaceBuilder::stretch`.
    at: Point2<f64>,
    mesh: usize,
    error: usize,
}
impl HasPosition for Node {
    type Scalar = f64;
    fn position(&self) -> Point2<f64> {
        self.at
    }
}
type Cdt = ConstrainedDelaunayTriangulation<Node, (), (), (), HierarchyHintGenerator<f64>>;

/// The mesh index of a frame corner, which stands for no point of the surface.
const FRAME: usize = usize::MAX;

/// Four corners well outside a face's points.
///
/// Border samples on one chart line would otherwise be the triangulation's own
/// outer hull, where spade can leave edges that overlap each other. It then
/// loses the way along the hull and reports a chord as blocked though nothing
/// is in its way. Inside a frame every sample is an interior point, and exact
/// predicates alone decide each insertion.
fn frame(nodes: &[Node], stretch: f64) -> [Node; 4] {
    let span = |value: fn(&Node) -> f64| {
        let low = nodes.iter().map(value).fold(f64::INFINITY, f64::min);
        let high = nodes.iter().map(value).fold(f64::NEG_INFINITY, f64::max);
        let reach = if high > low { high - low } else { 1.0 };
        [low - reach, high + reach]
    };
    let [x, y] = [span(|node| node.at.x), span(|node| node.at.y)];
    [[0, 0], [1, 0], [1, 1], [0, 1]].map(|[i, j]| Node {
        uv: Point2::new(x[i], y[j] / stretch),
        at: Point2::new(x[i], y[j]),
        mesh: FRAME,
        error: 0,
    })
}

type Segment = (Uv, Uv, usize, usize);

#[derive(Clone, Copy)]
struct BandCut {
    ends: [(Uv, usize); 2],
    sense: Sense,
}

impl BandCut {
    // The rails already have an authoritative set of samples. Rotate each
    // loop to an existing sample and lift its edges into one finite band.
    fn open(segments: &mut [Segment]) -> Result<Self, Refusal> {
        let choose = |row: f64, near: f64| {
            segments
                .iter()
                .filter(|(a, _, _, _)| a[1].to_bits() == row.to_bits())
                .map(|&(uv, _, index, _)| (align(uv, [near, row], [true, false]), index))
                .min_by(|(a, _), (b, _)| (a[0] - near).abs().total_cmp(&(b[0] - near).abs()))
                .ok_or_else(|| failure("periodic band is missing a sampled rail"))
        };
        let lower = choose(0.0, 0.0)?;
        let upper = choose(1.0, lower.0[0])?;
        let direction = segments
            .iter()
            .find(|(a, _, _, _)| a[1] == 0.0)
            .is_some_and(|(a, b, _, _)| a[0] < b[0]);
        let sense = if direction {
            Sense::Same
        } else {
            Sense::Reversed
        };
        let ends = [lower, upper];
        let mut winding = [0.0; 2];
        for (a, b, _, _) in segments {
            let row = usize::from(a[1].to_bits() == 1.0_f64.to_bits());
            if a[1].to_bits() != (row as f64).to_bits() || b[1].to_bits() != a[1].to_bits() {
                return Err(failure("periodic band rail leaves its chart row"));
            }
            let step = b[0] - a[0];
            if step == 0.0 || (step > 0.0) != (direction != (row == 1)) {
                return Err(failure(
                    "periodic band rails must wind in opposite directions",
                ));
            }
            winding[row] += step;
            let left = ends[row].0[0];
            let shift = libm::ceil(left - a[0].min(b[0]));
            a[0] += shift;
            b[0] += shift;
            if a[0].max(b[0]) > left + 1.0 {
                return Err(failure("periodic band seam crosses a rail segment"));
            }
        }
        if winding[0].abs().to_bits() != 1.0_f64.to_bits()
            || winding[1].abs().to_bits() != 1.0_f64.to_bits()
        {
            return Err(failure("periodic band rails must each wind once"));
        }
        Ok(Self { ends, sense })
    }

    fn lift(self, mut uv: Uv) -> Uv {
        let [lo, hi] = self.ends.map(|(end, _)| end[0]);
        let left = lo + (hi - lo) * uv[1];
        uv[0] += libm::ceil(left - uv[0]);
        uv
    }
}

#[derive(Default)]
struct EarlierRound {
    triangles: Vec<Triangle>,
    chord: f64,
}

impl EarlierRound {
    fn push(&mut self, triangle: Triangle, bound: f64) {
        self.triangles.push(triangle);
        self.chord = self.chord.max(bound);
    }
}

// A positional level need not prove a normal angle, but it must not emit a
// collapsed facet. Test the rounded coordinates with outward intervals.
fn separated_facet([a, b, c]: [[f64; 3]; 3]) -> bool {
    let point = |x| Interval::point(x).expect("finite mesh sample");
    let delta = |v: [f64; 3]| std::array::from_fn::<_, 3, _>(|i| point(v[i]) - point(a[i]));
    let u = delta(b);
    let v = delta(c);
    [(1, 2), (2, 0), (0, 1)].into_iter().any(|(i, j)| {
        let cross = u[i] * v[j] - u[j] * v[i];
        cross.is_finite() && !cross.contains_zero()
    })
}

/// The lattice of a face tiled in both or one of its periodic directions,
/// while only a margin of each neighbouring tile holds lattice seeds.
#[derive(Clone, Copy)]
struct Seeds {
    counts: [usize; 2],
    /// Cells of each neighbouring tile, next to the central one, that hold
    /// seeds; a full tile when equal to the count.
    margin: [i64; 2],
}

impl Seeds {
    /// Where the copies of the lattice, the trims and every refinement
    /// point are all present, in triangulation coordinates.
    fn region(&self, bounds: [[f64; 2]; 2], stretch: f64) -> [[f64; 2]; 2] {
        std::array::from_fn(|i| {
            if self.margin[i] >= self.counts[i] as i64 {
                return [f64::NEG_INFINITY, f64::INFINITY];
            }
            let width = bounds[i][1] - bounds[i][0];
            let reach = width * self.margin[i] as f64 / self.counts[i] as f64;
            let scale = if i == 1 { stretch } else { 1.0 };
            [
                (bounds[i][0] - reach) * scale,
                (bounds[i][1] + reach) * scale,
            ]
        })
    }
}

struct FaceBuilder<'a, 'p> {
    chart: &'a Chart,
    options: &'a MeshOptions,
    band: Option<BandCut>,
    collapsed_station: Option<f64>,
    // A cylinder trimmed obliquely, which gets ruled columns and rows.
    ruled: bool,
    // Delaunay distances use the seed-cell metric, not mixed turns and
    // millimetres. Samples and all certificates retain their original UVs.
    stretch: f64,
    unproved: bool,
    positions: &'a mut Positions<'p>,
    rails: &'a edges::Rails,
    wishes: &'a Wishes<'a>,
    cdt: Cdt,
    canonical: BTreeMap<[u64; 2], (usize, usize)>,
    errors: Vec<Rational>,
    filtered_errors: Vec<Interval>,
    interior_left: BTreeSet<(usize, usize)>,
    collar_edges: BTreeSet<[usize; 2]>,
    protected_band: Option<ProtectedBand>,
    prior_chords: &'a BTreeSet<(usize, usize)>,
    bounds: [[f64; 2]; 2],
    hessian: [Rational; 3],
    filtered_hessian: [Interval; 3],
    seeds: Option<Seeds>,
    dec: &'a mut Decider,
}

type ChartRows = BTreeMap<u64, BTreeMap<u64, FixedVertexHandle>>;

struct ProtectedBand {
    segments: Index<PlacedSegment>,
    points: Points,
    separation: f64,
    rows: Option<ChartRows>,
}

fn insert_row(
    rows: &mut ChartRows,
    uv: Point2<f64>,
    vertex: FixedVertexHandle,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    dec.charge_traversal(1)?;
    let [u, v] = key([uv.x, uv.y]);
    rows.entry(v).or_default().insert(u, vertex);
    Ok(())
}

impl ProtectedBand {
    fn separated(&self, at: Point2<f64>, dec: &mut Decider) -> Result<bool, Refusal> {
        self.points.separated(at, self.separation, dec)
    }

    fn admits(
        &self,
        cdt: &Cdt,
        at: Point2<f64>,
        labels: &[bool],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        dec.charge_traversal(1)?;
        let inside = match cdt.locate(at) {
            PositionInTriangulation::OnFace(face) => {
                labels[face.index()]
                    && cdt
                        .face(face)
                        .adjacent_edges()
                        .iter()
                        .any(|edge| !edge.is_constraint_edge())
            }
            PositionInTriangulation::OnEdge(edge) => {
                !cdt.is_constraint_edge(edge.as_undirected())
                    && labels[cdt.directed_edge(edge).face().index()]
            }
            _ => false,
        };
        Ok(inside && self.segments.clears(at, dec)? && self.separated(at, dec)?)
    }
}

fn refinement_uv(chart: &Chart, finite_band: bool, uv: Uv, round: bool) -> Uv {
    let mut uv = if finite_band { uv } else { chart.canonical(uv) };
    if round || finite_band {
        for (value, periodic) in uv.iter_mut().zip(chart.periodic) {
            if periodic {
                *value = chart::quantize_turn(*value);
            }
        }
    }
    uv
}

impl FaceBuilder<'_, '_> {
    fn protects_band(&self) -> bool {
        self.band.is_some()
            && matches!(
                self.chart.surface,
                Surface::BSpline(SplineSupport::RollingSaddle(_))
            )
    }

    fn spline_position(&mut self, uv: Uv, at: Point2<f64>) -> Result<[Interval; 3], Refusal> {
        let spline = self.chart.spline().expect("spline chart");
        if self.collapsed_station.is_some() {
            spline.evaluate_collapsed([at.x, at.y], self.dec)
        } else {
            spline.evaluate(uv, self.dec)
        }
    }

    fn node(&mut self, uv: Uv, boundary: Option<usize>) -> Result<Node, Refusal> {
        if self.positions.len() >= self.options.max_vertices {
            return Err(failure("face triangulation reached max_vertices"));
        }
        let canonical = self.chart.canonical(uv);
        let at = self.place(uv);
        let (mesh, error) = if let Some(&(mesh, error)) = self.canonical.get(&key(canonical)) {
            if boundary.is_some_and(|index| index != mesh) {
                return Err(failure(
                    "distinct boundary vertices collapse in the display chart",
                ));
            }
            (mesh, error)
        } else if self.unproved && self.chart.spline().is_none() {
            let mesh = if let Some(index) = boundary {
                index
            } else {
                let point = self.chart.preview_position(canonical, self.dec)?;
                let index = self.positions.len();
                self.positions.push(point);
                index
            };
            self.canonical.insert(key(canonical), (mesh, 0));
            (mesh, 0)
        } else {
            let replacement = boundary.map(|index| self.positions[index]);
            let (p, residual, filtered) = match self.chart.spline() {
                Some(spline) => {
                    let (p, bound) = if self.collapsed_station.is_some() {
                        let enclosed = self.spline_position(canonical, at)?;
                        SplineChart::rounded_vertex(enclosed, replacement)
                    } else {
                        spline.vertex(canonical, replacement, self.dec)?
                    };
                    if !bound.is_finite() {
                        return Err(failure("spline sample residual exceeds binary64"));
                    }
                    let residual = if self.unproved {
                        Rational::zero()
                    } else {
                        chart::q(bound.hi())
                    };
                    let filtered = if self.unproved || spline.patch_sampling() {
                        bound
                    } else {
                        Interval::from_rational(&residual)
                    };
                    (p, residual, filtered)
                }
                None => {
                    let (p, residual) = self.chart.sample(
                        canonical,
                        replacement,
                        &self.options.chord_tolerance,
                        self.dec,
                    )?;
                    let filtered = Interval::from_rational(&residual);
                    (p, residual, filtered)
                }
            };
            let mesh = if let Some(index) = boundary {
                index
            } else {
                let index = self.positions.len();
                self.positions.push(p);
                index
            };
            let error = self.errors.len();
            self.filtered_errors.push(filtered);
            self.errors.push(residual);
            self.canonical.insert(key(canonical), (mesh, error));
            (mesh, error)
        };
        Ok(Node {
            uv: Point2::new(uv[0], uv[1]),
            at,
            mesh,
            error,
        })
    }

    fn insert(
        &mut self,
        uv: Uv,
        boundary: Option<usize>,
    ) -> Result<spade::handles::FixedVertexHandle, Refusal> {
        if self.cdt.num_vertices() >= self.options.max_vertices {
            return Err(failure("face triangulation reached max_vertices"));
        }
        let node = self.node(uv, boundary)?;
        let vertex = self
            .cdt
            .insert(node)
            .map_err(|e| failure(format!("chart vertex insertion: {e}")))?;
        if let Some(band) = &mut self.protected_band {
            band.points.insert(node.at, self.dec)?;
            if let Some(rows) = &mut band.rows {
                insert_row(rows, node.uv, vertex, self.dec)?;
            }
        }
        Ok(vertex)
    }

    fn queue(
        &mut self,
        nodes: &mut Vec<Node>,
        indices: &mut BTreeMap<[u64; 2], usize>,
        uv: Uv,
        boundary: Option<usize>,
    ) -> Result<usize, Refusal> {
        let at = self.place(uv);
        let placed_key = key([at.x, at.y]);
        if let Some(&index) = indices.get(&placed_key) {
            if boundary.is_some_and(|mesh| mesh != nodes[index].mesh) {
                return Err(failure(
                    "distinct boundary vertices collapse in the display chart",
                ));
            }
            return Ok(index);
        }
        if nodes.len() >= self.options.max_vertices {
            return Err(failure("face triangulation reached max_vertices"));
        }
        let node = self.node(uv, boundary)?;
        let index = nodes.len();
        nodes.push(node);
        indices.insert(placed_key, index);
        if let Some(band) = &mut self.protected_band {
            band.points.insert(node.at, self.dec)?;
        }
        Ok(index)
    }

    fn load(&mut self, nodes: Vec<Node>) -> Result<(), Refusal> {
        if self.interior_left.is_empty() && self.collar_edges.is_empty() {
            // Without a border the face is the whole lattice, hull included.
            self.cdt = Cdt::bulk_load(nodes)
                .map_err(|error| failure(format!("chart bulk insertion: {error}")))?;
            return Ok(());
        }
        let mut cdt = Cdt::new();
        for corner in frame(&nodes, self.stretch) {
            cdt.insert(corner)
                .map_err(|error| failure(format!("chart frame insertion: {error}")))?;
        }
        // Points come in rows. One after the next, each would be joined to the
        // whole row before it, so every other point of those left goes first,
        // from far apart to neighbours.
        let mut handles = vec![FixedVertexHandle::from_index(0); nodes.len()];
        let mut stride = nodes.len().next_power_of_two();
        while stride > 0 {
            let first = if stride == nodes.len().next_power_of_two() {
                0
            } else {
                stride
            };
            for index in (first..nodes.len()).step_by((2 * stride).max(1)) {
                handles[index] = cdt
                    .insert(nodes[index])
                    .map_err(|error| failure(format!("chart vertex insertion: {error}")))?;
            }
            stride /= 2;
        }
        let constraints = (self.interior_left.iter().map(|&(a, b)| ([a, b], false)))
            .chain(self.collar_edges.iter().map(|&pair| (pair, true)));
        let mut interior_left = BTreeSet::new();
        let mut collar_edges = BTreeSet::new();
        let mut crossed = false;
        for (pair, collar) in constraints {
            let [a, b] = pair.map(|index| handles[index]);
            let made = cdt.try_add_constraint(a, b);
            if made.is_empty() || !collar && made.len() > 1 {
                // Another chord is in the way, or a sample of another edge lies
                // on this one.
                crossed = true;
                let on_chord = made.iter().skip(1).flat_map(|&piece| {
                    let sample = cdt.directed_edge(piece).from();
                    sample.out_edges().filter(|edge| edge.is_constraint_edge())
                });
                let blocking = cdt
                    .get_conflicting_edges_between_vertices(a, b)
                    .chain(on_chord)
                    .map(|edge| edge.vertices().map(|vertex| vertex.data().mesh));
                let own = [a, b].map(|vertex| cdt.vertex(vertex).data().mesh);
                for [first, last] in blocking.chain(std::iter::once(own)) {
                    self.wishes.split(first, last);
                }
                continue;
            }
            let (a, b) = (a.index(), b.index());
            if collar {
                collar_edges.insert([a.min(b), a.max(b)]);
            } else {
                interior_left.insert((a, b));
            }
        }
        if crossed {
            return Err(failure(crate::preview::CROSSED));
        }
        // The chart ends at a pole though the face goes on round it. Its row is
        // one point of the surface, and joined up it closes the face there.
        let mut poles = BTreeMap::<u64, Vec<(f64, FixedVertexHandle)>>::new();
        for (node, &handle) in nodes.iter().zip(&handles) {
            if self.chart.pole(node.uv.y) {
                let row = poles.entry(node.uv.y.to_bits()).or_default();
                row.push((node.uv.x, handle));
            }
        }
        for row in poles.values_mut() {
            row.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            for ends in row.windows(2) {
                if ends[0].1 != ends[1].1 {
                    cdt.try_add_constraint(ends[0].1, ends[1].1);
                }
            }
        }
        if let Some(rows) = self
            .protected_band
            .as_mut()
            .and_then(|band| band.rows.as_mut())
        {
            rows.clear();
            for vertex in cdt.vertices().filter(|vertex| vertex.data().mesh != FRAME) {
                insert_row(rows, vertex.data().uv, vertex.fix(), self.dec)?;
            }
        }
        self.cdt = cdt;
        self.interior_left = interior_left;
        self.collar_edges = collar_edges;
        Ok(())
    }

    /// The points the triangulation holds, for a new one on them.
    fn unload(&mut self) -> Vec<Node> {
        let corners = (self.cdt.vertices())
            .take_while(|vertex| vertex.data().mesh == FRAME)
            .count();
        let back = |(a, b): (usize, usize)| (a - corners, b - corners);
        self.interior_left = self.interior_left.iter().copied().map(back).collect();
        self.collar_edges = (self.collar_edges.iter())
            .map(|edge| edge.map(|index| index - corners))
            .collect();
        (self.cdt.vertices().skip(corners))
            .map(|vertex| *vertex.data())
            .collect()
    }

    fn tiled(&self) -> [bool; 2] {
        if self.band.is_some() {
            [false; 2]
        } else {
            self.chart.periodic
        }
    }

    fn refinement_uv(&self, uv: Uv, round: bool) -> Uv {
        refinement_uv(self.chart, self.band.is_some(), uv, round)
    }

    fn shifts(&self) -> impl Iterator<Item = Uv> + use<> {
        let u = if self.tiled()[0] { -1..=1 } else { 0..=0 };
        let v = if self.tiled()[1] { -1..=1 } else { 0..=0 };
        u.flat_map(move |i| v.clone().map(move |j| [f64::from(i), f64::from(j)]))
    }

    fn boundary(&mut self, segments: &[Segment], sense: Sense) -> Result<(), Refusal> {
        let mut nodes = Vec::new();
        let mut indices = BTreeMap::new();
        let protect_band = self.protects_band();
        for &(mut a, mut b, first, last) in segments {
            if protect_band {
                self.dec.charge_traversal(1)?;
            }
            for i in 0..2 {
                if self.tiled()[i] {
                    let shift = libm::floor(a[i]);
                    a[i] -= shift;
                    b[i] -= shift;
                }
            }
            for shift in self.shifts() {
                let a = self.queue(
                    &mut nodes,
                    &mut indices,
                    [a[0] + shift[0], a[1] + shift[1]],
                    Some(first),
                )?;
                let b = self.queue(
                    &mut nodes,
                    &mut indices,
                    [b[0] + shift[0], b[1] + shift[1]],
                    Some(last),
                )?;
                if a == b {
                    return Err(failure("boundary segment collapsed in parameter space"));
                }
                let pair = if sense == Sense::Same { (a, b) } else { (b, a) };
                self.interior_left.insert(pair);
            }
        }
        let anchors = if protect_band {
            self.dec.charge_traversal(segments.len() as u64)?;
            segments
                .iter()
                .map(|&(a, b, _, _)| {
                    SplineChart::rail_anchor(a, b, self.stretch)
                        .ok_or_else(|| failure("shared edge has no planned collar altitude"))
                })
                .collect::<Result<Vec<_>, _>>()?
        } else {
            Vec::new()
        };
        let seam_collars = if let Some(band) = self.band {
            let caps = if protect_band && self.options.angular_deviation.is_some() {
                Some(Self::seam_collar_points(
                    band, segments, &anchors, self.dec,
                )?)
            } else {
                None
            };
            let seam = self.seam(band, &anchors, caps, &mut nodes, &mut indices)?;
            caps.map(|points| (points, seam))
        } else {
            None
        };
        if protect_band {
            self.dec
                .charge_traversal(2 * self.interior_left.len() as u64)?;
            let segments_at: Vec<_> = self
                .interior_left
                .iter()
                .map(|&(a, b)| [nodes[a].at, nodes[b].at])
                .collect();
            let separation = segments_at
                .iter()
                .map(|[a, b]| libm::hypot(b.x - a.x, b.y - a.y))
                .fold(f64::INFINITY, f64::min)
                / 64.0;
            if !separation.is_finite() || separation <= 0.0 {
                return Err(failure("periodic band has no positive trim separation"));
            }
            let mut points = Points::default();
            for node in &nodes {
                points.insert(node.at, self.dec)?;
            }
            self.protected_band = Some(ProtectedBand {
                segments: Index::segments(segments_at, self.dec)?,
                points,
                separation,
                rows: self
                    .options
                    .angular_deviation
                    .as_ref()
                    .map(|_| BTreeMap::new()),
            });
            self.collar(segments, anchors, &mut nodes, &mut indices, seam_collars)?;
        }
        if let Some(trim) = &self.chart.fixed {
            self.fixed_cells(trim, &mut nodes, &mut indices)?;
        }
        self.load(nodes)
    }

    fn fixed_cells(
        &mut self,
        trim: &FixedTrim,
        nodes: &mut Vec<Node>,
        indices: &mut BTreeMap<[u64; 2], usize>,
    ) -> Result<(), Refusal> {
        // Freeze the interior sides of the rail cells before adding any free
        // points. A rejected facet can refine within its cell, not drive its
        // apex into a shared chord or move it across a knot.
        let [columns, rows] = &trim.axes;
        let mut previous = Vec::<usize>::with_capacity(rows.len());
        let mut current = Vec::<usize>::with_capacity(rows.len());
        for (i, &u) in columns.iter().enumerate() {
            let outer_column = i == 0 || i + 1 == columns.len();
            for (j, &v) in rows.iter().enumerate() {
                self.dec.charge_traversal(1)?;
                let uv = [u, v];
                let outer_row = j == 0 || j + 1 == rows.len();
                let vertex = if outer_row || outer_column {
                    let at = self.place(uv);
                    *indices
                        .get(&key([at.x, at.y]))
                        .ok_or_else(|| failure("fixed cell boundary has no shared sample"))?
                } else {
                    self.queue(nodes, indices, uv, None)?
                };
                if !outer_row && i != 0 {
                    let left = previous[j];
                    self.collar_edges
                        .insert([left.min(vertex), left.max(vertex)]);
                }
                if !outer_column && j != 0 {
                    let below = current[j - 1];
                    self.collar_edges
                        .insert([below.min(vertex), below.max(vertex)]);
                }
                current.push(vertex);
            }
            std::mem::swap(&mut previous, &mut current);
            current.clear();
        }
        Ok(())
    }

    fn seam_collar_points(
        band: BandCut,
        rails: &[Segment],
        anchors: &[Uv],
        dec: &mut Decider,
    ) -> Result<[Uv; 2], Refusal> {
        let [lo, hi] = band.ends.map(|(uv, _)| uv[0]);
        let at = |v| lo + (hi - lo) * v;
        let mut by_endpoint = BTreeMap::new();
        for (&(a, b, _, _), &apex) in rails.iter().zip(anchors) {
            dec.charge_traversal(2)?;
            by_endpoint.entry(key(a)).or_insert(apex);
            by_endpoint.entry(key(b)).or_insert(apex);
        }
        let mut caps = [[0.0; 2]; 2];
        for (row, (start, _)) in band.ends.into_iter().enumerate() {
            dec.charge_traversal(2)?;
            let right = *by_endpoint
                .get(&key(start))
                .ok_or_else(|| failure("seam collar has no first rail segment"))?;
            let mut left = *by_endpoint
                .get(&key([start[0] + 1.0, start[1]]))
                .ok_or_else(|| failure("seam collar has no last rail segment"))?;
            left[0] -= 1.0;
            let x = at(left[1]) - left[0];
            let y = right[0] - at(right[1]);
            if x <= 0.0 || y <= 0.0 {
                return Err(failure("seam collar apex is outside its copy of the band"));
            }
            let v = left[1] + (right[1] - left[1]) * (x / (x + y));
            caps[row] = [chart::quantize_turn(at(v)), v];
        }
        Ok(caps)
    }

    fn collar(
        &mut self,
        rails: &[Segment],
        anchors: Vec<Uv>,
        nodes: &mut Vec<Node>,
        indices: &mut BTreeMap<[u64; 2], usize>,
        seam_collars: Option<([Uv; 2], Vec<[usize; 2]>)>,
    ) -> Result<(), Refusal> {
        let band = self.band.expect("saddle band");
        let [lo, hi] = band.ends.map(|(uv, _)| uv[0]);
        #[derive(Clone, Copy)]
        struct Neighbor {
            apex: usize,
            endpoint: usize,
        }
        let mut neighbors = BTreeMap::<usize, [Option<Neighbor>; 2]>::new();
        for (&(a, b, _, _), inward) in rails.iter().zip(anchors) {
            self.dec.charge_traversal(1)?;
            let at = self.place(inward);
            let protected = self.protected_band.as_ref().expect("protected saddle band");
            if !chart::positive_turn([hi, 1.0], [lo, 0.0], inward)
                || !chart::positive_turn([lo + 1.0, 0.0], [hi + 1.0, 1.0], inward)
                || !protected.segments.clears(at, self.dec)?
                || !(a[0].min(b[0]) < inward[0] && inward[0] < a[0].max(b[0]))
                || !protected.separated(at, self.dec)?
            {
                return Err(failure("periodic band collar encroaches on its trim"));
            }
            let ends = [a, b].map(|uv| {
                let at = self.place(uv);
                indices[&key([at.x, at.y])]
            });
            let middle = self.queue(nodes, indices, inward, None)?;
            for end in ends {
                self.collar_edges.insert([end.min(middle), end.max(middle)]);
            }
            if self.options.angular_deviation.is_some() {
                let [left, right] = if a[0] < b[0] {
                    ends
                } else {
                    [ends[1], ends[0]]
                };
                neighbors.entry(left).or_default()[1] = Some(Neighbor {
                    apex: middle,
                    endpoint: right,
                });
                neighbors.entry(right).or_default()[0] = Some(Neighbor {
                    apex: middle,
                    endpoint: left,
                });
            }
        }
        let Some(angle) = &self.options.angular_deviation else {
            return Ok(());
        };
        let cosine = crate::controls::cosine_enclosure(angle, self.dec)?;
        let spline = self.chart.spline().expect("saddle band chart");
        let uv = |i: usize| [nodes[i].uv.x, nodes[i].uv.y];
        if let Some((caps, seam)) = seam_collars {
            for (row, cap) in caps.into_iter().enumerate() {
                let mut comparisons = 0;
                let tip = seam.binary_search_by(|pair| {
                    comparisons += 1;
                    nodes[pair[0]].uv.y.total_cmp(&cap[1])
                });
                self.dec.charge_traversal(comparisons)?;
                let tip = tip.map_err(|_| failure("seam collar has no planned tip"))?;
                let end = if row == 0 { 0 } else { seam.len() - 1 };
                for side in 0..2 {
                    let apex = neighbors[&seam[end][side]]
                        .into_iter()
                        .flatten()
                        .next()
                        .expect("one collar apex at each seam end")
                        .apex;
                    for pair in seam[end.min(tip)..=end.max(tip)].windows(2) {
                        self.dec.charge_traversal(1)?;
                        let mut triangle = [pair[0][side], pair[1][side], apex];
                        let [a, b, c] = triangle.map(uv);
                        if !chart::positive_turn(a, b, c) {
                            triangle.swap(0, 1);
                        }
                        let vertices = triangle.map(|i| self.positions[nodes[i].mesh]);
                        let residual = triangle
                            .iter()
                            .map(|&i| self.filtered_errors[nodes[i].error].hi())
                            .fold(0.0_f64, f64::max);
                        if !spline.collar_facet_fits(
                            &triangle.map(uv),
                            vertices,
                            residual,
                            self.options,
                            cosine,
                            self.dec,
                        )? {
                            return Err(failure(format!(
                                "periodic seam collar exceeds its facet certificate at {:?}",
                                triangle.map(uv),
                            )));
                        }
                        for endpoint in [pair[0][side], pair[1][side]] {
                            self.collar_edges
                                .insert([apex.min(endpoint), apex.max(endpoint)]);
                        }
                    }
                }
            }
        }
        for (rail, [left, right]) in neighbors {
            self.dec.charge_traversal(1)?;
            let (Some(left), Some(right)) = (left, right) else {
                continue;
            };
            let apex_indices = [left.apex, right.apex];
            let triangle = [rail, left.apex, right.apex];
            let bridge = CollarBridge {
                rail: [left.endpoint, rail, right.endpoint].map(uv),
                apices: apex_indices.map(uv),
                positions: triangle.map(|i| self.positions[nodes[i].mesh]),
                residual: triangle
                    .into_iter()
                    .map(|i| self.filtered_errors[nodes[i].error].hi())
                    .fold(0.0_f64, f64::max),
            };
            if spline.collar_bridge_fits(bridge, self.options, cosine, self.dec)? {
                self.collar_edges
                    .insert([left.apex.min(right.apex), left.apex.max(right.apex)]);
            }
        }
        Ok(())
    }

    fn seam(
        &mut self,
        band: BandCut,
        anchors: &[Uv],
        caps: Option<[Uv; 2]>,
        nodes: &mut Vec<Node>,
        indices: &mut BTreeMap<[u64; 2], usize>,
    ) -> Result<Vec<[usize; 2]>, Refusal> {
        let spline = self
            .chart
            .spline()
            .expect("a finite band has a spline chart");
        let chord = Interval::from_rational(&self.options.chord_tolerance.mul_pow2(-3));
        let cosine = self
            .options
            .angular_deviation
            .as_ref()
            .map(|angle| {
                if self.protects_band() {
                    crate::controls::cosine_enclosure(angle, self.dec)
                } else {
                    crate::controls::cosine_limit(angle, self.dec)
                        .map(|q| Interval::from_rational(&q))
                }
            })
            .transpose()?;
        let [(lo, lo_index), (hi, hi_index)] = band.ends;
        self.dec.charge_traversal(anchors.len() as u64)?;
        let anchor_positions: Vec<_> = anchors.iter().map(|&uv| self.place(uv)).collect();
        let anchors = Index::anchors(anchor_positions, self.dec)?;
        let mut points = vec![lo];
        let mut pending = if let Some([a, b]) = caps {
            vec![(b, hi, 2), (a, b, 2), (lo, a, 2)]
        } else {
            vec![(lo, hi, 0)]
        };
        while let Some((a, b, depth)) = pending.pop() {
            let middle = [
                chart::quantize_turn(a[0].midpoint(b[0])),
                a[1].midpoint(b[1]),
            ];
            let within_length = if let Some(limit) = &self.options.max_edge_length {
                let [a, b] = [a, b].map(|uv| {
                    let uv = self.chart.canonical(uv);
                    self.canonical.get(&key(uv)).map_or_else(
                        || spline.evaluate(uv, self.dec).map(|p| p.map(|x| x.mid())),
                        |&(index, _)| Ok(self.positions[index]),
                    )
                });
                crate::controls::length_squared(a?, b?) <= limit * limit
            } else {
                true
            };
            let cuts = [
                [self.place(a), self.place(b)],
                [
                    self.place([a[0] + 1.0, a[1]]),
                    self.place([b[0] + 1.0, b[1]]),
                ],
            ];
            // Both seam copies use the stricter subdivision. Resolve their
            // encroachment before either one becomes a fixed constraint.
            if anchors.clears(cuts[0], self.dec)?
                && anchors.clears(cuts[1], self.dec)?
                && within_length
                && spline.seam_within([a, middle, b], chord, cosine, self.dec)?
            {
                points.push(b);
                continue;
            }
            if depth == 48
                || points.len().saturating_add(pending.len()) >= self.options.max_vertices
            {
                return Err(failure("periodic band seam exceeds the subdivision limit"));
            }
            pending.push((middle, b, depth + 1));
            pending.push((a, middle, depth + 1));
        }

        // Both copies use the same canonical UV and mesh vertex. In parameter
        // space they are independent boundary constraints with opposite winding.
        let last = points.len() - 1;
        let mut seam = Vec::with_capacity(points.len());
        let mut previous: Option<[usize; 2]> = None;
        for (i, uv) in points.into_iter().enumerate() {
            let boundary = if i == 0 {
                Some(lo_index)
            } else if i == last {
                Some(hi_index)
            } else {
                None
            };
            let left = self.queue(nodes, indices, uv, boundary)?;
            let right = self.queue(nodes, indices, [uv[0] + 1.0, uv[1]], boundary)?;
            if let Some([a, b]) = previous {
                self.interior_left.extend([(left, a), (b, right)]);
            }
            previous = Some([left, right]);
            seam.push([left, right]);
        }
        Ok(seam)
    }

    fn place(&self, uv: Uv) -> Point2<f64> {
        let point = if let Some(station) = self.collapsed_station {
            let y = uv[1] - station;
            Point2::new(uv[0] * y.abs(), if y == 0.0 { 0.0 } else { y })
        } else {
            Point2::new(uv[0], uv[1] * self.stretch)
        };
        if self.unproved {
            // Keep the sampled UV; only the CDT coordinates need Spade's range.
            spade::mitigate_underflow(point)
        } else {
            point
        }
    }

    fn unplace_collapsed(station: f64, [x, y]: Uv) -> Uv {
        if y == 0.0 {
            return [0.0, station];
        }
        [(x / y.abs()).clamp(0.0, 1.0), (station + y).clamp(0.0, 1.0)]
    }

    fn midpoint(station: Option<f64>, a: Node, b: Node) -> Uv {
        if let Some(station) = station {
            Self::unplace_collapsed(station, [a.at.x.midpoint(b.at.x), a.at.y.midpoint(b.at.y)])
        } else {
            [a.uv.x.midpoint(b.uv.x), a.uv.y.midpoint(b.uv.y)]
        }
    }

    fn free_point(&mut self, uv: Uv) -> Result<bool, Refusal> {
        match self.cdt.locate(self.place(uv)) {
            PositionInTriangulation::OnVertex(_) => return Ok(false),
            PositionInTriangulation::OnEdge(e)
                if self.cdt.is_constraint_edge(e.as_undirected()) =>
            {
                return Ok(false);
            }
            // Rounding can put a point of a collapsed cell outside the trim.
            PositionInTriangulation::OnFace(face)
                if self.collapsed_station.is_some()
                    && (self.cdt.face(face).vertices().iter())
                        .any(|vertex| vertex.data().mesh == FRAME) =>
            {
                return Ok(false);
            }
            _ => {}
        }
        self.insert(uv, None)?;
        Ok(true)
    }

    /// Points of a lattice too near a border chord: strictly inside its diametral
    /// disk, or nearer to one of its ends than a quarter of its length. Columns
    /// and rows are sorted, and the triangulation sees them through `stretch`.
    ///
    /// A seed there leaves a thin facet on a shared chord. However finely the
    /// chord were split, the facet would keep the height the lattice happened
    /// to give it. This is Ruppert's rule for points that encroach a segment.
    /// The floating test selects seeds and proves nothing: `finish` still
    /// certifies every facet. The row of a pole stays whole, since it is one
    /// point of the surface and closes the face there.
    ///
    /// A chord along a ruling of a cylinder lies on the surface, and a facet
    /// between it and another ruling is flat however thin. Such a chord can be as
    /// long as the part, and its disk would take every column of the wall. It
    /// keeps only its own column clear.
    fn encroached_lattice(
        &self,
        columns: &[f64],
        rows: &[f64],
    ) -> Result<BTreeSet<[u64; 2]>, Refusal> {
        let mut protected = BTreeSet::new();
        for edge in (self.cdt.undirected_edges()).filter(|edge| {
            edge.is_constraint_edge() && !self.on_pole(edge.vertices().map(|v| v.data().uv))
        }) {
            self.dec.check_deadline()?;
            let [a, b] = edge.positions();
            let radius = libm::hypot(a.x - b.x, a.y - b.y) * 0.5;
            let [x, y] = [(a.x + b.x) * 0.5, (a.y + b.y) * 0.5];
            let (reach, clear) = (radius * 1.5, radius * radius * 0.25);
            let ruling = self.ruled && (a.x - b.x).abs() <= SAME_COLUMN;
            let across = if ruling { SAME_COLUMN } else { reach };
            let first = columns.partition_point(|u| *u < x - across);
            for &u in columns[first..].iter().take_while(|u| **u <= x + across) {
                let low = rows.partition_point(|v| *v * self.stretch < y - reach);
                for &v in rows[low..]
                    .iter()
                    .take_while(|v| **v * self.stretch <= y + reach)
                    .filter(|v| !self.chart.pole(**v))
                {
                    let at = v * self.stretch;
                    let [from, to] = [a, b].map(|end| [u - end.x, at - end.y]);
                    let square = |d: [f64; 2]| d[0] * d[0] + d[1] * d[1];
                    if from[0] * to[0] + from[1] * to[1] < 0.0
                        || square(from) < clear
                        || square(to) < clear
                    {
                        protected.insert(key([u, v]));
                    }
                }
            }
        }
        Ok(protected)
    }

    /// Whether a `du` by `dv` chart cell of a cylinder already meets the edge limit,
    /// or leaves any excess to a single split of its diagonal.
    ///
    /// A cylinder chart needs fine columns for its chord but no rows, and its turns
    /// and millimetres are not one metric. A long edge left to `finish` therefore
    /// splits off the columns, and Delaunay refinement then spreads toward square
    /// chart cells: near a million vertices on a strip 10 mm long. Seeding rows keeps
    /// the lattice instead. This estimate only sizes that seed grid; `finish` still
    /// measures every returned edge.
    fn cylinder_cell_fits(&self, du: f64, dv: f64) -> bool {
        let Some(limit) = self.edge_limit() else {
            return true;
        };
        let around = self.hessian[0].to_f64_nearest() * du / std::f64::consts::TAU;
        dv <= limit * 0.5 || libm::sqrt(around * around + dv * dv) <= limit
    }

    /// Rows for the columns of a cylinder: as far apart as the columns at the
    /// heights of the border, and further with the distance from it.
    ///
    /// Every facet between two rulings is flat whatever its length, so rows only
    /// have to lead from the points of the border to whole columns. Evenly spaced
    /// ones would put half a million facets on a hole 0.1 across and 30 long.
    fn graded_rows(&self, step: f64, columns: usize) -> Result<Vec<f64>, Refusal> {
        let [low, high] = self.bounds[1];
        let mut heights: Vec<_> = (self.cdt.undirected_edges())
            .filter(|edge| edge.is_constraint_edge())
            .flat_map(|edge| edge.vertices().map(|vertex| vertex.data().uv.y))
            .chain([low, high])
            .collect();
        heights.sort_unstable_by(f64::total_cmp);
        let mut rows = vec![low];
        let mut v = low;
        let mut next = 0;
        loop {
            self.dec.check_deadline()?;
            while next < heights.len() && heights[next] <= v {
                next += 1;
            }
            let Some(above) = heights.get(next) else {
                break;
            };
            let clear = (v - heights[next - 1]).min(above - v);
            v += step + 0.5 * clear;
            if v >= high {
                break;
            }
            rows.push(v);
            if rows.len().saturating_mul(columns) > self.options.max_vertices {
                return Err(failure("tolerance exceeds the deterministic grid budget"));
            }
        }
        rows.push(high);
        Ok(rows)
    }

    fn edge_limit(&self) -> Option<f64> {
        let limit = self.options.max_edge_length.as_ref()?;
        matches!(
            self.chart.surface,
            Surface::Cylinder(_) | Surface::EllipticCylinder(_)
        )
        .then(|| limit.to_f64_nearest())
    }

    /// The shared columns a cylinder's interior rows need, and their widest gap
    /// inside the trim. A rail sampled for a tighter neighbouring surface must not
    /// repeat its samples on every row, so one period keeps only the columns its
    /// own chord, angle and length ask for. Each kept column is a rail sample, and
    /// the periodic copies stay bit-identical shifts.
    fn row_columns(
        &self,
        columns: &[f64],
        widest_gap: f64,
        angular_step: Option<&Rational>,
    ) -> (Vec<f64>, f64) {
        let tolerance = self.options.chord_tolerance.to_f64_nearest();
        let curvature = self.hessian[0].to_f64_nearest();
        let chord = libm::sqrt(4.0 * tolerance / curvature);
        let angle = angular_step.map_or(f64::INFINITY, |step| {
            step.to_f64_nearest() * 0.5 / self.chart.normal_scale.to_f64_nearest()
        });
        let length = self.edge_limit().map_or(f64::INFINITY, |limit| {
            limit * 0.75 * std::f64::consts::TAU / curvature
        });
        // Two columns of a full turn would lay its front on its back. The edges
        // take at most an eighth of a turn at once, and so do the rows.
        let target = chord.min(angle).min(length).min(0.125);
        let period: Vec<_> = columns
            .iter()
            .copied()
            .filter(|u| (0.0..1.0).contains(u))
            .collect();
        let mut kept = Vec::<f64>::new();
        let mut empty_after = Vec::<bool>::new();
        let mut du = 0.0_f64;
        for (i, &u) in period.iter().enumerate() {
            let next = period.get(i + 1).copied();
            // A gap wider than any boundary segment lies outside the trim.
            let after_empty = i > 0 && u - period[i - 1] > widest_gap;
            let before_empty = next.is_some_and(|next| next - u > widest_gap);
            let needed = next
                .zip(kept.last())
                .is_some_and(|(next, last)| next - last > target);
            if i == 0 || next.is_none() || after_empty || before_empty || needed {
                if let Some(last) = kept.last().filter(|_| !after_empty) {
                    du = du.max((u - last).next_up());
                }
                kept.push(u);
                empty_after.push(before_empty);
            }
        }
        // With no edge limit a gap between kept columns can be wider than the
        // target, so free columns fill it evenly. The last gap wraps the period.
        if self.edge_limit().is_none() {
            let mut filled = Vec::with_capacity(kept.len());
            du = 0.0;
            for (i, &u) in kept.iter().enumerate() {
                let next = kept.get(i + 1).copied().unwrap_or(kept[0] + 1.0);
                let gap = next - u;
                filled.push(u);
                if empty_after[i] || (i + 1 == kept.len() && gap > widest_gap) {
                    continue;
                }
                let parts = libm::ceil(gap / target).max(1.0);
                for part in 1..parts as usize {
                    filled.push(u + gap * part as f64 / parts);
                }
                du = du.max((gap / parts).next_up());
            }
            kept = filled;
        }
        let mut lifted: Vec<_> = self
            .shifts()
            .flat_map(|shift| kept.iter().map(move |u| u + shift[0]).collect::<Vec<_>>())
            .collect();
        lifted.sort_unstable_by(f64::total_cmp);
        (lifted, du)
    }

    fn grid(&mut self) -> Result<(), Refusal> {
        if let Some(spline) = self.chart.spline() {
            let angular = self.options.angular_deviation.is_some();
            let angular_band = angular && self.protects_band();
            let angular_pipe = angular
                && matches!(
                    self.chart.surface,
                    Surface::BSpline(SplineSupport::RollingPipe(_))
                );
            // Angular bands can use the split chord proof during refinement.
            // Without it, leave room for triangles spanning the fixed collar.
            let chord = if spline.patch_sampling() || angular_pipe || angular_band {
                self.options.chord_tolerance.clone()
            } else {
                self.options.chord_tolerance.mul_pow2(-1)
            };
            let remaining = if spline.patch_sampling() {
                self.options.max_vertices
            } else {
                self.options
                    .max_vertices
                    .saturating_sub(self.positions.len())
            };
            let mut grid = spline.seed_grid(
                &chord,
                self.options.angular_deviation.as_ref(),
                remaining,
                self.dec,
            )?;
            for uv in &mut grid {
                *uv = self.chart.canonical(*uv);
                if let Some(band) = self.band {
                    *uv = band.lift(*uv);
                }
            }
            // Use the fixed trim before inserting any seeds. Remove those
            // outside it and protect the shared segments' diametral disks,
            // as for analytic trim lattices.
            let labels = self.labels()?;
            let protect_band = self.protects_band();
            if protect_band {
                let trim = self.protected_band.as_ref().expect("protected saddle band");
                let mut accepted = Vec::with_capacity(grid.len());
                for uv in grid {
                    if trim.admits(&self.cdt, self.place(uv), &labels, self.dec)? {
                        accepted.push(uv);
                    }
                }
                grid = accepted;
            } else {
                grid.retain(|&uv| match self.cdt.locate(self.place(uv)) {
                    PositionInTriangulation::OnFace(f) => labels[f.index()],
                    PositionInTriangulation::OnEdge(e) => {
                        !self.cdt.is_constraint_edge(e.as_undirected())
                            && labels[self.cdt.directed_edge(e).face().index()]
                    }
                    _ => false,
                });
            }
            let at_x = |uv: Uv| {
                if self.collapsed_station.is_some() {
                    self.place(uv).x
                } else {
                    uv[0]
                }
            };
            grid.sort_by(|a, b| at_x(*a).total_cmp(&at_x(*b)).then(a[1].total_cmp(&b[1])));
            let mut protected = BTreeSet::new();
            if !protect_band {
                for edge in self
                    .cdt
                    .undirected_edges()
                    .filter(|edge| edge.is_constraint_edge())
                {
                    self.dec.check_deadline()?;
                    let [a, b] = edge.positions();
                    let radius = libm::hypot(a.x - b.x, a.y - b.y) * 0.5;
                    let middle = (a.x + b.x) * 0.5;
                    let first = grid.partition_point(|uv| at_x(*uv) < middle - radius);
                    for &uv in grid[first..]
                        .iter()
                        .take_while(|uv| at_x(**uv) <= middle + radius)
                    {
                        let at = self.place(uv);
                        if (at.x - a.x) * (at.x - b.x) + (at.y - a.y) * (at.y - b.y) < 0.0 {
                            protected.insert(key(uv));
                        }
                    }
                }
            }
            for uv in grid {
                if let Some(trim) = &self.protected_band
                    && !trim.separated(self.place(uv), self.dec)?
                {
                    continue;
                }
                if !protected.contains(&key(uv)) {
                    for shift in self.shifts() {
                        self.free_point([uv[0] + shift[0], uv[1] + shift[1]])?;
                    }
                }
            }
            return Ok(());
        }
        let widths = self.bounds.map(|b| b[1] - b[0]);
        let bounded_torus =
            matches!(self.chart.surface, Surface::Torus(_)) && !self.chart.periodic[1];
        let angular_step = self
            .options
            .angular_deviation
            .as_ref()
            .map(|limit| {
                catallax_numbers::Ball::pi_checked(chart::BITS, self.dec)
                    .map(|pi| limit / &pi.hi().mul_pow2(1))
            })
            .transpose()?;
        // Columns follow a cylinder's straight rulings, so a facet between two of
        // them lies flat however long it is. A free grid staggers its points
        // against a trim that runs along the rows, and its slivers stand up off
        // the surface, where centroid refinement only makes them thinner.
        let ruled = self.ruled && self.cdt.num_vertices() > 0;
        // No column gap inside a trim is wider than its widest boundary segment.
        let widest_segment = (ruled || self.edge_limit().is_some()).then(|| {
            self.cdt
                .undirected_edges()
                .filter(|edge| edge.is_constraint_edge())
                .map(|edge| {
                    let [a, b] = edge.positions();
                    (a.x - b.x).abs()
                })
                .fold(0.0_f64, f64::max)
        });
        let edge_rows =
            ruled || widest_segment.is_some_and(|du| !self.cylinder_cell_fits(du, widths[1]));
        let rail_grid = matches!(self.chart.surface, Surface::Cone(_))
            || (bounded_torus && angular_step.is_some())
            || edge_rows;
        let mut rail_u: Vec<_> = if rail_grid {
            self.cdt
                .vertices()
                .filter(|vertex| vertex.data().mesh != FRAME)
                .map(|vertex| vertex.data().uv.x)
                .collect()
        } else {
            Vec::new()
        };
        rail_u.sort_unstable_by(f64::total_cmp);
        // Keep distinct shared samples, but not nearly coincident interior
        // columns caused by rounding one longitude to adjacent chart quanta.
        rail_u.dedup_by(|a, b| (*a - *b).abs() <= SAME_COLUMN);
        // A partial face's rows must not count the empty arc beyond its trim.
        let widest_gap = widest_segment
            .filter(|_| edge_rows)
            .unwrap_or(f64::INFINITY);
        let mut rail_du = rail_u
            .windows(2)
            .map(|pair| pair[1] - pair[0])
            .filter(|gap| *gap <= widest_gap)
            .map(f64::next_up)
            .fold(0.0_f64, f64::max);
        // Shared rails already resolve longitude more finely than a free grid.
        // Use their actual maximum gap, then refine only the other parameter.
        // The strict margin guarantees that the fixed longitude can meet both
        // controls. Sparse/partial trims retain the general two-dimensional grid.
        let align_rails = rail_du > 0.0
            && (ruled
                || chord_bound(&[[0.0, 0.0], [rail_du, 0.0]], &self.hessian)
                    <= self.options.chord_tolerance.mul_pow2(-2)
                    && angular_step
                        .as_ref()
                        .is_none_or(|step| chart::q(rail_du) <= step.mul_pow2(-1)));
        if !align_rails {
            rail_u.clear();
        }
        let edge_rows = edge_rows && align_rails;
        if edge_rows {
            (rail_u, rail_du) = self.row_columns(&rail_u, widest_gap, angular_step.as_ref());
        }
        let mut counts = [1usize; 2];
        for (i, count) in counts.iter_mut().enumerate() {
            if self.tiled()[i] {
                *count = 8;
            }
        }
        if self.unproved && !matches!(self.chart.surface, Surface::Plane(_)) {
            // Curved end trims need interior axial rows even on a linear ruling.
            counts[1] = counts[1].max(8);
        }
        // Reserve a quarter of the chord budget for endpoint replacement.
        // finish still certifies every facet at the full requested limit.
        let chord_limit = if align_rails {
            &self.options.chord_tolerance * &Rational::from_ratio(3, 4).unwrap()
        } else {
            self.options.chord_tolerance.mul_pow2(-1)
        };
        loop {
            let du = if align_rails {
                rail_du
            } else {
                widths[0] / counts[0] as f64
            };
            let dv = widths[1] / counts[1] as f64;
            let chord_reached = chord_bound(&[[0.0, 0.0], [du, dv]], &self.hessian) <= chord_limit;
            let (angular_reached, angular_dimension) = if let Some(step) = &angular_step {
                let u = match self.chart.surface {
                    Surface::Plane(_) => Rational::zero(),
                    Surface::EllipticCylinder(_) => &chart::q(du) * &self.chart.normal_scale,
                    _ => chart::q(du),
                };
                let v = if matches!(self.chart.surface, Surface::Sphere(_) | Surface::Torus(_)) {
                    chart::q(dv)
                } else {
                    Rational::zero()
                };
                (&u + &v <= *step, usize::from(v > u))
            } else {
                (true, 0)
            };
            let edge_reached = ruled || !edge_rows || self.cylinder_cell_fits(du, dv);
            if chord_reached && angular_reached && edge_reached {
                break;
            }
            let dimension = if chord_reached {
                // A thin surface can meet its chord bound before its normals
                // are resolved. Seed both angular directions rather than
                // repeatedly inserting centroids into a chord-only grid.
                angular_dimension
            } else {
                let u = &self.hessian[0] * &chart::q(du) * chart::q(du);
                let v = &self.hessian[2] * &chart::q(dv) * chart::q(dv);
                usize::from(v > u)
            };
            // A cone's mixed derivative also needs axial subdivisions.
            let dimension = if align_rails {
                1
            } else if !bounded_torus
                && !self.hessian[1].is_zero()
                && counts[dimension] > counts[1 - dimension] * 2
            {
                1 - dimension
            } else {
                dimension
            };
            counts[dimension] = counts[dimension]
                .checked_mul(2)
                .ok_or_else(|| failure("grid size overflow"))?;
            let columns = if align_rails { rail_u.len() } else { counts[0] };
            if columns.saturating_mul(counts[1]) > self.options.max_vertices {
                return Err(failure("tolerance exceeds the deterministic grid budget"));
            }
        }
        let du = if align_rails {
            rail_du
        } else {
            widths[0] / counts[0] as f64
        };
        // Rows as far apart as columns keep a lattice, whose every triangle
        // spans one column, and leave Delaunay nothing to stagger.
        let around = self.hessian[0].to_f64_nearest() * du / std::f64::consts::TAU;
        let graded = (ruled && around > 0.0)
            .then(|| self.graded_rows(around, rail_u.len()))
            .transpose()?;
        let dv = if graded.is_some() {
            around
        } else {
            widths[1] / counts[1] as f64
        };
        let stretch = du / dv;
        if stretch.is_finite() && stretch > 0.0 && stretch.to_bits() != self.stretch.to_bits() {
            self.stretch = stretch;
            let mut nodes = self.unload();
            for node in &mut nodes {
                node.at = self.place([node.uv.x, node.uv.y]);
            }
            self.load(nodes)?;
        }
        // A tiled face needs copies of its lattice only where a kept facet's
        // empty circle can reach. Seed a margin of each neighbouring tile;
        // `finish` widens it wherever a kept facet's circle leaves it.
        // Only a face tiled both ways pays nine copies; the preview keeps
        // whole tiles, since it does not check kept facets.
        let partial = self.tiled() == [true, true]
            && !self.unproved
            && !align_rails
            && !ruled
            && self.band.is_none()
            && self.collapsed_station.is_none();
        let margin: [i64; 2] = std::array::from_fn(|i| {
            let full = counts[i] as i64;
            if partial {
                (full / 16).max(2).min(full)
            } else {
                full
            }
        });
        if (0..2).any(|i| self.tiled()[i] && margin[i] < counts[i] as i64) {
            self.seeds = Some(Seeds { counts, margin });
        }
        let ranges: [(i64, i64); 2] = std::array::from_fn(|i| {
            if self.tiled()[i] {
                (-margin[i], counts[i] as i64 + margin[i])
            } else {
                (0, counts[i] as i64)
            }
        });
        // An untrimmed periodic grid has no constraints or excluded seeds.
        // Count its temporary copies before allocating them, not while queuing.
        if self.cdt.num_vertices() == 0
            && self.chart.corner_planes.is_none()
            && !self.chart.great_circle_sector
            && matches!(self.chart.surface, Surface::Sphere(_) | Surface::Torus(_))
            && ranges
                .iter()
                .map(|(lo, hi)| (hi - lo + 1) as usize)
                .fold(1usize, usize::saturating_mul)
                > self.options.max_vertices
        {
            return Err(failure("face triangulation reached max_vertices"));
        }
        let bounds = self.bounds;
        let parameter = move |dimension: usize, index: i64| {
            if index == counts[dimension] as i64 {
                return bounds[dimension][1];
            }
            bounds[dimension][0] + widths[dimension] * index as f64 / counts[dimension] as f64
        };
        let columns: Vec<_> = if align_rails {
            rail_u
        } else {
            (ranges[0].0..=ranges[0].1)
                .map(|i| parameter(0, i))
                .collect()
        };
        let rows = graded.unwrap_or_else(|| {
            (ranges[1].0..=ranges[1].1)
                .map(|j| parameter(1, j))
                .collect()
        });
        let protected = if angular_step.is_some() || ruled && align_rails {
            self.encroached_lattice(&columns, &rows)?
        } else {
            BTreeSet::new()
        };
        let mut queued = None;
        for u in columns {
            for &v in &rows {
                // Align interior rows with shared rails. A staggered major-circle
                // chord can dominate a thin tube's minor-direction tangent, and
                // centroid refinement only makes that triangle's altitude smaller.
                // Boundary samples already own the end rows, including their
                // projection residuals; do not seed nearly coincident rail copies.
                if align_rails && bounds[1].contains(&v) && !self.chart.pole(v) {
                    continue;
                }
                let uv = [u, v];
                if protected.contains(&key(uv)) || self.chart.outside_corner(uv, self.dec)? {
                    continue;
                }
                // Query the fixed boundary triangulation before bulk loading.
                // A new point on a rail would split only this face's constraint
                // and destroy the shared polyline on its adjacent face.
                match self.cdt.locate(self.place(uv)) {
                    PositionInTriangulation::OnVertex(_) => continue,
                    PositionInTriangulation::OnEdge(edge)
                        if self.cdt.is_constraint_edge(edge.as_undirected()) =>
                    {
                        continue;
                    }
                    _ => {}
                }
                let (nodes, indices) = queued.get_or_insert_with(|| {
                    let nodes = self.unload();
                    let indices = nodes
                        .iter()
                        .enumerate()
                        .map(|(i, node)| (key([node.at.x, node.at.y]), i))
                        .collect();
                    (nodes, indices)
                });
                self.queue(nodes, indices, uv, None)?;
            }
        }
        if let Some((nodes, indices)) = queued {
            drop(indices);
            self.load(nodes)
        } else {
            Ok(())
        }
    }

    /// Doubles the seeded margin of each neighbouring tile, up to the whole
    /// tile, and seeds the new rows and columns as `grid` does. False when
    /// every tile is already whole.
    fn widen_seeds(&mut self) -> Result<bool, Refusal> {
        let Some(seeds) = self.seeds else {
            return Ok(false);
        };
        let tiled = self.tiled();
        let wider: [i64; 2] = std::array::from_fn(|i| {
            if tiled[i] {
                (seeds.margin[i] * 2).min(seeds.counts[i] as i64)
            } else {
                0
            }
        });
        let span = |margin: [i64; 2], i: usize| {
            if tiled[i] {
                (-margin[i], seeds.counts[i] as i64 + margin[i])
            } else {
                (0, seeds.counts[i] as i64)
            }
        };
        let (old, new) = (
            [span(seeds.margin, 0), span(seeds.margin, 1)],
            [span(wider, 0), span(wider, 1)],
        );
        let bounds = self.bounds;
        let parameter = |dimension: usize, index: i64| {
            bounds[dimension][0]
                + (bounds[dimension][1] - bounds[dimension][0]) * index as f64
                    / seeds.counts[dimension] as f64
        };
        let lines = [0, 1].map(|axis| -> Vec<_> {
            (new[axis].0..=new[axis].1)
                .map(|index| parameter(axis, index))
                .collect()
        });
        let protected = if self.options.angular_deviation.is_some() {
            self.encroached_lattice(&lines[0], &lines[1])?
        } else {
            BTreeSet::new()
        };
        for i in new[0].0..=new[0].1 {
            for j in new[1].0..=new[1].1 {
                if (old[0].0..=old[0].1).contains(&i) && (old[1].0..=old[1].1).contains(&j) {
                    continue;
                }
                self.dec.check_deadline()?;
                let uv = [parameter(0, i), parameter(1, j)];
                if protected.contains(&key(uv)) || self.chart.outside_corner(uv, self.dec)? {
                    continue;
                }
                self.free_point(uv)?;
            }
        }
        let whole = (0..2).all(|i| !tiled[i] || wider[i] >= seeds.counts[i] as i64);
        self.seeds = (!whole).then_some(Seeds {
            margin: wider,
            ..seeds
        });
        Ok(true)
    }

    /// Whether an edge of the chart runs along a pole, all of it one point.
    fn on_pole(&self, [a, b]: [Point2<f64>; 2]) -> bool {
        a.y.to_bits() == b.y.to_bits() && self.chart.pole(a.y)
    }

    fn labels(&self) -> Result<Vec<bool>, Refusal> {
        // Classify the periodic quotient, not the finite copies' outer hull.
        // Incomplete far-away loop copies must not connect interior and exterior.
        let triangle_key = |points: [Point2<f64>; 3]| {
            // Preserve the relative lifts of all three vertices. Reducing each
            // vertex modulo one aliases triangles on opposite sides of a seam.
            let shift = self.period_shift(points.map(|p| [p.x, p.y]));
            let mut keys = points.map(|p| {
                let mut uv = [p.x, p.y];
                for i in 0..2 {
                    uv[i] -= shift[i];
                    if uv[i] == 0.0 {
                        uv[i] = 0.0;
                    }
                }
                key(uv)
            });
            keys.sort_unstable();
            keys
        };
        // A facet at a corner of the frame is no part of the chart, so no region
        // reaches through it and none contains it.
        let outer =
            |vertex: &spade::handles::VertexHandle<'_, Node, _, _, _>| vertex.data().mesh == FRAME;
        let mut central = BTreeMap::new();
        for f in self.cdt.inner_faces() {
            if f.vertices().iter().any(outer) {
                continue;
            }
            let points = f.vertices().map(|vertex| vertex.data().uv);
            if self.central(points.map(|p| [p.x, p.y])) {
                central.insert(triangle_key(points), f.fix());
            }
        }
        let mut labels = vec![None; self.cdt.num_all_faces()];
        for &start in central.values() {
            if labels[start.index()].is_some() {
                continue;
            }
            let mut group = vec![];
            let mut queue = VecDeque::from([start]);
            let mut seen = BTreeSet::from([start.index()]);
            let mut seed = None;
            let mut open = false;
            while let Some(f) = queue.pop_front() {
                group.push(f.index());
                for e in self.cdt.face(f).adjacent_edges() {
                    let pair = (e.from().index(), e.to().index());
                    if self.on_pole([e.from(), e.to()].map(|v| v.data().uv)) {
                        // The edge is one point of the surface, and nothing of
                        // the chart lies beyond it.
                        continue;
                    }
                    let collar = self
                        .collar_edges
                        .contains(&[pair.0.min(pair.1), pair.0.max(pair.1)]);
                    if e.is_constraint_edge() && !collar {
                        let left = self.interior_left.contains(&pair);
                        let right = self.interior_left.contains(&(pair.1, pair.0));
                        if left == right {
                            return Err(failure("a boundary constraint was split or overlapped"));
                        }
                        if seed.is_some_and(|s| s != left) {
                            return Err(failure(
                                "inconsistent oriented boundary regions at this accuracy",
                            ));
                        }
                        seed = Some(left);
                    } else if let Some(other) = e.rev().face().as_inner() {
                        if other.vertices().iter().any(outer) {
                            open |= e.from().data().mesh != e.to().data().mesh;
                        } else if let Some(&other) = central.get(&triangle_key(
                            other.vertices().map(|vertex| vertex.data().uv),
                        )) && seen.insert(other.index())
                        {
                            queue.push_back(other);
                        }
                    }
                }
            }
            let inside = seed.unwrap_or(self.interior_left.is_empty());
            // Beyond the outermost copies of a chart tiled both ways lies only
            // what `widen_seeds` has yet to fill.
            if inside && open && self.tiled() != [true, true] {
                return Err(failure(
                    "a boundary leaves its face open at this display accuracy",
                ));
            }
            for index in group {
                labels[index] = Some(inside);
            }
        }
        Ok(labels.into_iter().map(|v| v.unwrap_or(false)).collect())
    }

    /// The whole periods that take a facet to the copy the mesh keeps: the
    /// one whose least vertex parameter in each tiled direction lies in the
    /// first period. Each facet of a periodic triangulation has exactly one
    /// such copy.
    ///
    /// The copies of the tiled triangulation are exact shifts, but where
    /// Delaunay has a tie, such as the diagonal of a rectangular lattice cell,
    /// insertion order breaks it, and two copies can break it differently.
    /// Both facets of a lattice cell share the cell's least column and row,
    /// so they come from one copy. Choosing by centroid instead takes the two
    /// halves of a cell that straddles the seam from two copies, and where
    /// those copies chose different diagonals the halves overlap.
    fn period_shift(&self, uvs: [Uv; 3]) -> Uv {
        std::array::from_fn(|i| {
            if self.tiled()[i] {
                libm::floor(uvs[0][i].min(uvs[1][i]).min(uvs[2][i]))
            } else {
                0.0
            }
        })
    }

    /// Whether the mesh keeps this copy of a facet. See `period_shift`.
    fn central(&self, uvs: [Uv; 3]) -> bool {
        self.period_shift(uvs) == [0.0, 0.0]
    }

    /// Whether a shared chord keeps a facet beside it from facing the surface.
    ///
    /// The chord leaves the surface by its sagitta, so a facet of height h on
    /// it turns by about the sagitta over h, whatever lies inside the face. The
    /// next point goes to the facet's centroid, at a third of its height. Once
    /// the chord would take half of the allowance there, only a shorter chord
    /// can help. A point nearer to it than that would turn the facet further.
    fn held_off(
        &self,
        side: [Node; 2],
        facet: [[f64; 3]; 3],
        limit: &Rational,
    ) -> Result<bool, Refusal> {
        let limit = limit.to_f64_nearest();
        if limit >= std::f64::consts::FRAC_PI_2 {
            return Ok(false);
        }
        let between = |p: [f64; 3], q: [f64; 3]| std::array::from_fn::<_, 3, _>(|i| q[i] - p[i]);
        let length = |v: [f64; 3]| libm::hypot(libm::hypot(v[0], v[1]), v[2]);
        let [first, last] = side.map(|node| self.positions[node.mesh]);
        let middle = std::array::from_fn(|i| first[i].midpoint(last[i]));
        let uv = Self::midpoint(None, side[0], side[1]);
        let on_surface = self
            .chart
            .preview_position(self.chart.canonical(uv), self.dec)?;
        let sagitta = length(between(middle, on_surface));
        let [u, v] = [between(facet[0], facet[1]), between(facet[0], facet[2])];
        let area = length([
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]);
        let height = area / length(between(first, last));
        Ok(sagitta > 0.5 * libm::tan(limit) * height / 3.0)
    }

    fn ear_point(&self, uvs: &[Uv; 3], center: Uv) -> Result<Uv, Refusal> {
        let point = self.refinement_uv(center, true);
        let point = self.refinement_uv(point, false);
        let lifted = align(point, center, self.tiled());
        // Strict orientation certifies an interior chart point, rather than a
        // rounded point on the shared polyline. Uncertain filters remain exact.
        let placed = |uv| {
            if self.collapsed_station.is_some() {
                let p = self.place(uv);
                [p.x, p.y]
            } else {
                uv
            }
        };
        let inside = (0..3).all(|i| {
            chart::positive_turn(placed(uvs[i]), placed(uvs[(i + 1) % 3]), placed(lifted))
        });
        if !inside {
            return Err(failure(
                "shared-rail ear has no interior point at chart precision",
            ));
        }
        Ok(point)
    }

    /// The middles of those free sides between two border samples that an earlier
    /// face or edge has already, or that this face has twice. Four facets would
    /// meet in such a side: see `preview::sides`.
    fn doubled(&self, labels: &[bool]) -> Vec<Uv> {
        let mut own: BTreeMap<(usize, usize), u32> = BTreeMap::new();
        let mut free = Vec::new();
        for facet in (self.cdt.inner_faces()).filter(|facet| labels[facet.index()]) {
            let uv = facet.vertices().map(|v| [v.data().uv.x, v.data().uv.y]);
            let [a, b, c] = facet.vertices().map(|v| v.data().mesh);
            if a == b || b == c || c == a || !self.central(uv) {
                continue;
            }
            for side in facet.adjacent_edges() {
                let ends = [side.from(), side.to()].map(|v| *v.data());
                let [a, b] = ends.map(|node| node.mesh);
                let pair = (a.min(b), a.max(b));
                *own.entry(pair).or_default() += 1;
                if !side.is_constraint_edge() {
                    free.push((pair, ends.map(|node| node.uv)));
                }
            }
        }
        free.retain(|(pair, _)| own[pair] > 2 || self.prior_chords.contains(pair));
        free.into_iter()
            .map(|(_, [a, b])| self.chart.canonical([a.x.midpoint(b.x), a.y.midpoint(b.y)]))
            .collect()
    }

    /// Samples facets for preview refinement. These checks are not bounds.
    fn finish_preview(&mut self, face: FaceId, sense: Sense) -> Result<Vec<Triangle>, Refusal> {
        let tolerance = self.options.chord_tolerance.to_f64_nearest();
        let angle = self
            .options
            .angular_deviation
            .as_ref()
            .map(|v| v.to_f64_nearest());
        for _ in 0..32 {
            self.dec.check_deadline()?;
            let labels = self.labels()?;
            let mut pending = BTreeMap::new();
            let mut triangles = Vec::new();
            // The facets between the border and the frame are no part of the face.
            for triangle in (self.cdt.inner_faces()).filter(|facet| labels[facet.index()]) {
                self.dec.check_deadline()?;
                let uv = triangle.vertices().map(|v| [v.data().uv.x, v.data().uv.y]);
                let center = std::array::from_fn(|i| (uv[0][i] + uv[1][i] + uv[2][i]) / 3.0);
                if !self.central(uv) {
                    continue;
                }
                let mut vertices = triangle.vertices().map(|vertex| vertex.data().mesh);
                if vertices[0] == vertices[1]
                    || vertices[1] == vertices[2]
                    || vertices[0] == vertices[2]
                {
                    continue;
                }
                let p = vertices.map(|i| self.positions[i]);
                let ab: [f64; 3] = std::array::from_fn(|i| p[1][i] - p[0][i]);
                let ac: [f64; 3] = std::array::from_fn(|i| p[2][i] - p[0][i]);
                let cross: [f64; 3] = std::array::from_fn(|i| {
                    ab[(i + 1) % 3] * ac[(i + 2) % 3] - ab[(i + 2) % 3] * ac[(i + 1) % 3]
                });
                // A facet with its corners in one line has no normal to judge, as
                // beside a cone's point. Its neighbours still meet in it.
                let norm = cross.iter().map(|x| x * x).sum::<f64>().sqrt();
                let angle = angle.filter(|_| norm > 0.0);
                let mut refine = false;
                for weights in [
                    [0.5, 0.5, 0.0],
                    [0.0, 0.5, 0.5],
                    [0.5, 0.0, 0.5],
                    [1.0 / 3.0; 3],
                ] {
                    let parameter =
                        std::array::from_fn(|i| (0..3).map(|j| weights[j] * uv[j][i]).sum::<f64>());
                    let actual = self
                        .chart
                        .preview_position(self.chart.canonical(parameter), self.dec)?;
                    let linear: [f64; 3] =
                        std::array::from_fn(|i| (0..3).map(|j| weights[j] * p[j][i]).sum::<f64>());
                    let distance = (0..3)
                        .map(|i| (actual[i] - linear[i]).powi(2))
                        .sum::<f64>()
                        .sqrt();
                    refine |= distance > tolerance;
                    if let Some(angle) = angle {
                        let (normal, _) = self
                            .chart
                            .filtered_normal(parameter)
                            .ok_or_else(|| failure("preview normal is not finite"))?;
                        let normal = normal.map(|v| v.mid());
                        let length = normal.iter().map(|x| x * x).sum::<f64>().sqrt();
                        let cosine =
                            (0..3).map(|i| cross[i] * normal[i]).sum::<f64>() / (norm * length);
                        refine |= !cosine.is_finite() || cosine.clamp(-1.0, 1.0).acos() > angle;
                    }
                }
                if refine {
                    let edge = triangle
                        .adjacent_edges()
                        .into_iter()
                        .filter(|edge| !edge.is_constraint_edge())
                        .map(|edge| {
                            let a = edge.from().data().uv;
                            let b = edge.to().data().uv;
                            let span = (a.x - b.x).abs()
                                + if self.chart.periodic[1] {
                                    (a.y - b.y).abs()
                                } else {
                                    0.0
                                };
                            (span, [(a.x + b.x) * 0.5, (a.y + b.y) * 0.5])
                        })
                        .max_by(|a, b| a.0.total_cmp(&b.0));
                    let point = edge.map_or(center, |(_, point)| point);
                    let point = self.chart.canonical(point);
                    pending.insert(key(point), point);
                    continue;
                }
                if sense == Sense::Reversed {
                    vertices.swap(1, 2);
                }
                let first = (0..3).min_by_key(|&i| vertices[i]).unwrap();
                vertices.rotate_left(first);
                triangles.push(Triangle { vertices, face });
            }
            let whole = pending.is_empty();
            if whole {
                for point in self.doubled(&labels) {
                    pending.insert(key(point), point);
                }
            }
            let mut added = false;
            for point in pending.into_values() {
                for shift in self.shifts() {
                    added |= self.free_point([point[0] + shift[0], point[1] + shift[1]])?;
                }
            }
            if !added && whole {
                triangles.sort_unstable_by_key(|t| t.vertices);
                return Ok(triangles);
            }
            if !added {
                return Err(failure(
                    "preview sampling cannot resolve its visual targets",
                ));
            }
        }
        Err(failure("preview sampling reached its refinement limit"))
    }

    fn finish(
        &mut self,
        face: FaceId,
        sense: Sense,
        lower: Option<&mut [Option<FaceVariant>; 2]>,
    ) -> Result<(Vec<Triangle>, Rational, Rational, Option<Rational>), Refusal> {
        let filtered_tolerance = Interval::from_rational(&self.options.chord_tolerance);
        let mut lower = lower;
        let goals = lower.as_ref().map(|_| {
            [
                &self.options.chord_tolerance * &Rational::from_i64(10),
                self.options.chord_tolerance.mul_pow2(1),
            ]
        });
        let spline = self.chart.spline();
        let fixed = self.chart.fixed.is_some();
        let collapsed_station = self.collapsed_station.is_some();
        let protect_band = self.protects_band();
        let cosine = if spline.is_some() && !fixed {
            self.options
                .angular_deviation
                .as_ref()
                .map(|angle| {
                    if spline.is_some_and(SplineChart::has_normal_cover) {
                        crate::controls::cosine_enclosure(angle, self.dec)
                    } else {
                        crate::controls::cosine_limit(angle, self.dec)
                            .map(|q| Interval::from_rational(&q))
                    }
                })
                .transpose()?
        } else {
            None
        };
        let mut certificates = BTreeMap::<[usize; 3], (Rational, Rational)>::new();
        let mut angular_failures = BTreeMap::new();
        let chart = self.chart;
        let finite_band = self.band.is_some();
        let stretch = self.stretch;
        let unproved = self.unproved;
        let place_band = |[u, v]: Uv| {
            let point = Point2::new(u, v * stretch);
            if unproved {
                spade::mitigate_underflow(point)
            } else {
                point
            }
        };
        let round = |uv| refinement_uv(chart, finite_band, uv, true);
        let mut widen = false;
        for pass in 0..CENTROID_ROUNDS + SPLIT_ROUNDS {
            self.dec.check_deadline()?;
            if widen {
                widen = false;
                self.widen_seeds()?;
            }
            let labels = self.labels()?;
            let trim = self.protected_band.as_ref();
            // Where only a margin of the neighbouring tiles is seeded, a kept
            // facet is the facet full tiling would give when its empty
            // circle stays inside that margin.
            let seeded = self
                .seeds
                .map(|seeds| seeds.region(self.bounds, self.stretch));
            let mut unfaithful = false;
            let mut coarse_border = false;
            let mut pending = BTreeMap::new();
            let mut angular_rows = BTreeSet::new();
            let mut triangles = Vec::new();
            let mut maximum = Rational::zero();
            let mut aspect = Rational::zero();
            let mut earlier = lower
                .as_ref()
                .filter(|lower| lower[1].is_none())
                .map(|_| EarlierRound::default());
            for f in self.cdt.inner_faces() {
                if protect_band && labels[f.index()] {
                    self.dec.charge_traversal(1)?;
                }
                if let Some(region) = seeded
                    && !unfaithful
                {
                    let uv = f.vertices().map(|v| v.data().uv);
                    if self.central(uv.map(|p| [p.x, p.y])) {
                        let (middle, radius_sq) = f.circumcircle();
                        let radius = radius_sq.sqrt();
                        unfaithful = !(radius.is_finite()
                            && middle.x - radius >= region[0][0]
                            && middle.x + radius <= region[0][1]
                            && middle.y - radius >= region[1][0]
                            && middle.y + radius <= region[1][1]);
                    }
                }
                if !labels[f.index()] {
                    continue;
                }
                let nodes = f.vertices().map(|v| *v.data());
                let uvs = nodes.map(|v| [v.uv.x, v.uv.y]);
                let at = nodes.map(|n| [n.at.x, n.at.y]);
                let average =
                    |uv: [Uv; 3]| std::array::from_fn(|i| (uv[0][i] + uv[1][i] + uv[2][i]) / 3.0);
                let center = if let Some(station) = self.collapsed_station {
                    Self::unplace_collapsed(station, average(at))
                } else {
                    average(uvs)
                };
                if !self.central(uvs) {
                    continue;
                }
                let mut vertices = nodes.map(|n| n.mesh);
                if vertices[0] == vertices[1]
                    || vertices[1] == vertices[2]
                    || vertices[2] == vertices[0]
                {
                    if protect_band {
                        return Err(failure("periodic band facet repeats a mesh vertex"));
                    }
                    if fixed {
                        if !self.chart.fixed.as_ref().is_some_and(|trim| trim.apex) {
                            return Err(failure("fixed trim facet repeats a mesh vertex"));
                        }
                        // The repeated vertices map the collapsed cell half
                        // onto an edge of the retained half. Its positional
                        // proof still covers surface points in that half.
                        let replacement = nodes
                            .iter()
                            .map(|n| self.filtered_errors[n.error].hi())
                            .fold(0.0_f64, f64::max);
                        let bound = spline.expect("fixed spline chart").chord(&uvs, self.dec)?
                            + Interval::point(replacement).unwrap();
                        if bound.hi() > filtered_tolerance.lo() {
                            return Err(failure(
                                "collapsed trim facet exceeds its chord tolerance",
                            ));
                        }
                        maximum = maximum.max(chart::q(bound.hi()));
                    }
                    continue;
                }
                if (protect_band || fixed) && !chart::positive_turn(uvs[0], uvs[1], uvs[2]) {
                    return Err(failure(if fixed {
                        "fixed band facet has no positive parameter area"
                    } else {
                        "periodic band has no positive parameter area"
                    }));
                }
                if self.rails.contains_triangle(vertices) {
                    earlier = None;
                    let point = self.ear_point(&uvs, center)?;
                    pending.insert(key(point), point);
                    continue;
                }
                // A face-local diagonal must not become a second shared edge.
                // Two incident faces can otherwise emit the same boundary-only
                // triangle in opposite directions, producing four edge uses.
                let mut split = false;
                for edge in f.adjacent_edges() {
                    let a = *edge.from().data();
                    let b = *edge.to().data();
                    if !edge.is_constraint_edge()
                        && self
                            .prior_chords
                            .contains(&(a.mesh.min(b.mesh), a.mesh.max(b.mesh)))
                    {
                        let midpoint = if collapsed_station {
                            Self::midpoint(self.collapsed_station, a, b)
                        } else {
                            [(a.uv.x + b.uv.x) * 0.5, (a.uv.y + b.uv.y) * 0.5]
                        };
                        let midpoint = self.refinement_uv(midpoint, false);
                        pending.insert(key(midpoint), midpoint);
                        split = true;
                    }
                }
                if split {
                    earlier = None;
                    continue;
                }
                // A later CDT round does not move an unchanged spline facet.
                // Key by the cyclic vertex order to retain its proved normal.
                let first = (0..3).min_by_key(|&i| vertices[i]).unwrap();
                let mut certificate_key = vertices;
                certificate_key.rotate_left(first);
                if let Some((error, ratio)) = certificates.get(&certificate_key) {
                    maximum = maximum.max(error.clone());
                    aspect = aspect.max(ratio.clone());
                    vertices = certificate_key;
                    if sense == Sense::Reversed {
                        vertices.swap(1, 2);
                    }
                    if let Some(earlier) = &mut earlier {
                        earlier.push(
                            Triangle { vertices, face },
                            error.to_f64_nearest().next_up(),
                        );
                    }
                    triangles.push(Triangle { vertices, face });
                    continue;
                }
                let residual = nodes.iter().map(|n| &self.errors[n.error]).max().unwrap();
                let filtered_residual = nodes
                    .iter()
                    .map(|n| self.filtered_errors[n.error].hi())
                    .fold(0.0_f64, f64::max);
                let vmax = uvs[0][1].abs().max(uvs[1][1].abs()).max(uvs[2][1].abs());
                let mut normal_bounds = None;
                let filtered = if let Some(spline) = spline {
                    let replacement = Interval::point(filtered_residual).unwrap();
                    let chord = if collapsed_station {
                        let (chord, bounds) = spline.collapsed_facet(at, self.dec)?;
                        normal_bounds = Some(bounds);
                        chord
                    } else {
                        spline.chord_with_limit(
                            &uvs,
                            (filtered_tolerance - replacement).lo(),
                            self.dec,
                        )?
                    };
                    chord + replacement
                } else if matches!(self.chart.surface, Surface::Cone(_)) {
                    let scale = Interval::point(vmax).unwrap()
                        / Interval::point(self.bounds[1][0].abs().max(self.bounds[1][1].abs()))
                            .unwrap();
                    let h = [
                        self.filtered_hessian[0] * scale,
                        self.filtered_hessian[1],
                        self.filtered_hessian[2],
                    ];
                    chart::filtered_chord_bound(&uvs, &h)
                        + Interval::point(filtered_residual).unwrap()
                } else {
                    chart::filtered_chord_bound(&uvs, &self.filtered_hessian)
                        + Interval::point(filtered_residual).unwrap()
                };
                if earlier.is_some() {
                    if !filtered.is_finite()
                        || filtered.hi() > goals.as_ref().unwrap()[0].to_f64_nearest()
                        || !separated_facet(vertices.map(|i| self.positions[i]))
                    {
                        earlier = None;
                    } else if let Some(earlier) = &mut earlier {
                        let mut vertices = certificate_key;
                        if sense == Sense::Reversed {
                            vertices.swap(1, 2);
                        }
                        earlier.push(Triangle { vertices, face }, filtered.hi());
                    }
                }
                if !fixed && let Some(limit) = &self.options.max_edge_length {
                    let lengths = std::array::from_fn::<_, 3, _>(|i| {
                        crate::controls::length_squared(
                            self.positions[vertices[i]],
                            self.positions[vertices[(i + 1) % 3]],
                        )
                    });
                    let longest = (0..3).max_by_key(|&i| &lengths[i]).unwrap();
                    if lengths[longest] > limit * limit {
                        let next = (longest + 1) % 3;
                        let midpoint = if collapsed_station {
                            Self::midpoint(self.collapsed_station, nodes[longest], nodes[next])
                        } else {
                            std::array::from_fn(|i| (uvs[longest][i] + uvs[next][i]) * 0.5)
                        };
                        let midpoint = self.refinement_uv(midpoint, false);
                        pending.insert(key(midpoint), midpoint);
                        continue;
                    }
                }
                let station = self.collapsed_station;
                // Once centroid rounds run out, a facet that still fails is
                // thin across a trim or a row of vertices: its centroid lands
                // on the same line every round. Split its longest free edge.
                let split_edge =
                    self.band.is_some() || collapsed_station || fixed || pass >= CENTROID_ROUNDS;
                let refine_at =
                    |prefer_transverse: bool, dec: &mut Decider| -> Result<Uv, Refusal> {
                        if !split_edge {
                            return Ok(center);
                        }
                        if prefer_transverse {
                            let mut best = None::<(f64, Uv)>;
                            for edge in f
                                .adjacent_edges()
                                .into_iter()
                                .filter(|edge| !edge.is_constraint_edge())
                            {
                                let a = *edge.from().data();
                                let b = *edge.to().data();
                                let span = (a.uv.y - b.uv.y).abs();
                                if span == 0.0 {
                                    continue;
                                }
                                // The midpoint can encroach while a point farther
                                // along this same edge clears the trim.
                                for weight in [0.5, 0.25, 0.75, 0.125, 0.875, 0.0625, 0.9375] {
                                    dec.charge_traversal(1)?;
                                    let point = round([
                                        a.uv.x + weight * (b.uv.x - a.uv.x),
                                        a.uv.y + weight * (b.uv.y - a.uv.y),
                                    ]);
                                    let at = place_band(point);
                                    if matches!(
                                    self.cdt.locate(at),
                                        PositionInTriangulation::OnEdge(found)
                                            if found.as_undirected() == edge.fix().as_undirected()
                                    ) && trim
                                        .expect("protected saddle band")
                                        .admits(&self.cdt, at, &labels, dec)?
                                    {
                                        if best.is_none_or(|(previous, _)| span >= previous) {
                                            best = Some((span, point));
                                        }
                                        break;
                                    }
                                }
                            }
                            if let Some((_, point)) = best {
                                // Inserting on the free edge removes it from the CDT.
                                return Ok(point);
                            }
                        }
                        // A centroid can leave the long edge of a thin facet
                        // intact. Split a free edge so its chord span shrinks.
                        let point = f
                            .adjacent_edges()
                            .into_iter()
                            .filter(|edge| !edge.is_constraint_edge())
                            .map(|edge| {
                                let a = *edge.from().data();
                                let b = *edge.to().data();
                                let length = libm::hypot(a.at.x - b.at.x, a.at.y - b.at.y);
                                (length, Self::midpoint(station, a, b))
                            })
                            .max_by(|a, b| a.0.total_cmp(&b.0))
                            .map_or(center, |(_, point)| point);
                        if !protect_band {
                            return Ok(point);
                        }
                        let at = f.circumcenter();
                        let circumcenter = [at.x, at.y / stretch];
                        for uv in [circumcenter, point, center].map(round) {
                            if uv[0].is_finite()
                                && uv[1].is_finite()
                                && trim.expect("protected saddle band").admits(
                                    &self.cdt,
                                    place_band(uv),
                                    &labels,
                                    dec,
                                )?
                            {
                                return Ok(uv);
                            }
                        }
                        Ok(center)
                    };
                let mut error = if self.unproved {
                    (filtered.hi() <= filtered_tolerance.lo()).then(Rational::zero)
                } else {
                    let (interpolation, replacement) = if spline.is_some()
                        || filtered.is_finite() && filtered.hi() <= filtered_tolerance.lo()
                    {
                        if !filtered.is_finite() {
                            return Err(failure("spline interpolation bound exceeds binary64"));
                        }
                        (chart::q(filtered.hi()), Rational::zero())
                    } else {
                        let hessian = self.chart.hessian(vmax, self.dec)?;
                        (chord_bound(&uvs, &hessian), residual.clone())
                    };
                    checked_triangle_bound(
                        &interpolation,
                        &replacement,
                        &self.options.chord_tolerance,
                    )
                };
                let positions = vertices.map(|i| self.positions[i]);
                if error.is_none()
                    && protect_band
                    && cosine.is_some()
                    && let Some(spline) = spline
                {
                    let bound = spline.split_chord(&uvs, positions, filtered_residual, self.dec)?;
                    if bound.is_finite() {
                        error = checked_triangle_bound(
                            &chart::q(bound.hi()),
                            &Rational::zero(),
                            &self.options.chord_tolerance,
                        );
                    }
                }
                let Some(error) = error else {
                    let center = round(refine_at(false, self.dec)?);
                    pending.insert(key(center), center);
                    continue;
                };
                let angular_limit = if spline.is_some() {
                    None
                } else {
                    self.options.angular_deviation.as_ref()
                };
                let (ratio, mut angular_reached) = if self.unproved && !fixed {
                    // The preview omits the aspect report. Its chart chord
                    // and rounded-facet normal still qualify the geometry.
                    (Rational::zero(), true)
                } else {
                    let (ratio, angular_reached) = crate::controls::quality(
                        self.chart,
                        &uvs,
                        positions,
                        angular_limit,
                        self.dec,
                    )?;
                    let ratio = ratio.ok_or_else(|| failure("display triangle has zero area"))?;
                    (ratio, angular_reached)
                };
                let mut angle_violation = false;
                if let Some(spline) = spline
                    && !fixed
                {
                    angular_reached = if let Some(bounds) = normal_bounds {
                        spline.facet_normals_within(bounds, positions, cosine, self.dec)?
                    } else {
                        let mut chart_key = uvs.map(key);
                        chart_key.rotate_left(first);
                        let key = (certificate_key, chart_key);
                        let proof = if let Some(&proof) = angular_failures.get(&key) {
                            proof
                        } else {
                            let proof = spline.normal_proof(&uvs, positions, cosine, self.dec)?;
                            if protect_band && cosine.is_some() && proof != NormalProof::Proven {
                                angular_failures.insert(key, proof);
                            }
                            proof
                        };
                        angle_violation = proof == NormalProof::Violation;
                        proof == NormalProof::Proven
                    };
                }
                if !angular_reached && let Some(limit) = angular_limit {
                    let sides: Vec<_> = (f.adjacent_edges().into_iter())
                        .filter(|edge| edge.is_constraint_edge())
                        .map(|edge| [*edge.from().data(), *edge.to().data()])
                        .collect();
                    let mut asked = false;
                    for side in sides {
                        asked |= self.held_off(side, positions, limit)?
                            && self.wishes.split(side[0].mesh, side[1].mesh);
                    }
                    if asked {
                        coarse_border = true;
                        continue;
                    }
                }
                if !angular_reached {
                    let center = round(refine_at(protect_band && angle_violation, self.dec)?);
                    if protect_band
                        && angle_violation
                        && let Some(spline) = spline
                        && let PositionInTriangulation::OnEdge(handle) =
                            self.cdt.locate(self.place(center))
                    {
                        let edge = self.cdt.directed_edge(handle);
                        let a = edge.from().data().uv;
                        let b = edge.to().data().uv;
                        if (a.x - b.x) == 0.0 && (a.y - b.y) != 0.0 {
                            angular_rows.insert((
                                spline.longitudinal_span(a.x),
                                key([a.y.min(b.y), a.y.max(b.y)]),
                            ));
                        }
                    }
                    pending.insert(key(center), center);
                    continue;
                }
                if spline.is_some() {
                    certificates.insert(certificate_key, (error.clone(), ratio.clone()));
                }
                aspect = aspect.max(ratio);
                maximum = maximum.max(error);
                if sense == Sense::Reversed {
                    vertices.swap(1, 2);
                }
                let min = (0..3).min_by_key(|&i| vertices[i]).unwrap();
                vertices.rotate_left(min);
                triangles.push(Triangle { vertices, face });
            }
            if coarse_border {
                return Err(failure(
                    "a shared edge is too coarse for the facets beside it to face the surface",
                ));
            }
            if unfaithful && self.seeds.is_some() {
                // Widen the copies, then classify and certify the facets again.
                widen = true;
                continue;
            }
            if !angular_rows.is_empty()
                && let Some(spline) = spline
            {
                // A split can otherwise transfer a long transverse span to
                // the next column of an aligned grid. Split the matching
                // free edges in the strip and the matching column immediately
                // beyond each end, while their endpoints still exist.
                self.dec.charge_traversal(angular_rows.len() as u64)?;
                let active_ranges: BTreeSet<_> =
                    angular_rows.iter().map(|&(_, range)| range).collect();
                let trim = trim.expect("protected saddle band");
                let rows = trim.rows.as_ref().expect("angular saddle rows");
                for range in active_ranges {
                    self.dec.charge_traversal(2)?;
                    let [Some(a), Some(b)] = range.map(|station| rows.get(&station)) else {
                        continue;
                    };
                    let (short, long) = if a.len() <= b.len() { (a, b) } else { (b, a) };
                    let mut columns = Vec::new();
                    for (u, &from) in short {
                        self.dec.charge_traversal(1)?;
                        let Some(&to) = long.get(u) else {
                            continue;
                        };
                        for edge in self.cdt.vertex(from).out_edges() {
                            self.dec.charge_traversal(1)?;
                            if edge.to().fix() != to {
                                continue;
                            }
                            let edge = edge.as_undirected();
                            if !edge.is_constraint_edge() {
                                let [a, b] = edge.vertices().map(|v| v.data().uv);
                                let active =
                                    angular_rows.contains(&(spline.longitudinal_span(a.x), range));
                                columns.push(([a.x, a.y.midpoint(b.y)], edge.fix(), active));
                            }
                            break;
                        }
                    }
                    let mut comparisons = 0;
                    columns.sort_unstable_by(|a, b| {
                        comparisons += 1;
                        a.0[0].total_cmp(&b.0[0])
                    });
                    self.dec.charge_traversal(comparisons)?;
                    for (i, &(point, target, active)) in columns.iter().enumerate() {
                        self.dec.charge_traversal(1)?;
                        let neighbor = i.checked_sub(1).is_some_and(|j| columns[j].2)
                            || columns.get(i + 1).is_some_and(|column| column.2);
                        if !active && !neighbor {
                            continue;
                        }
                        if matches!(
                            self.cdt.locate(self.place(point)),
                            PositionInTriangulation::OnEdge(found) if found.as_undirected() == target
                        ) && trim.admits(&self.cdt, place_band(point), &labels, self.dec)?
                        {
                            pending.insert(key(point), point);
                        }
                    }
                }
            }
            if pending.is_empty() {
                triangles.sort_unstable_by_key(|t| t.vertices);
                return Ok((
                    triangles,
                    maximum,
                    aspect,
                    if fixed {
                        None
                    } else {
                        self.options.angular_deviation.clone()
                    },
                ));
            }
            if let (Some(mut earlier), Some(goals), Some(lower)) =
                (earlier, &goals, lower.as_deref_mut())
                && earlier.chord.is_finite()
            {
                let chord = chart::q(earlier.chord).max(maximum);
                let slot = if chord <= goals[1] {
                    Some(1)
                } else if chord <= goals[0] && lower[0].is_none() {
                    Some(0)
                } else {
                    None
                };
                if let Some(slot) = slot
                    && !earlier.triangles.is_empty()
                {
                    earlier.triangles.sort_unstable_by_key(|t| t.vertices);
                    lower[slot] = Some(FaceVariant {
                        triangles: earlier.triangles,
                        chord,
                        local_slots: Vec::new(),
                    });
                }
            }
            if let Some(trim) = trim {
                let mut accepted = BTreeMap::new();
                for (key, point) in pending {
                    if trim.admits(&self.cdt, place_band(point), &labels, self.dec)? {
                        accepted.insert(key, point);
                    }
                }
                pending = accepted;
                if pending.is_empty() {
                    return Err(failure(
                        "periodic band has no refinement point clear of its fixed trim",
                    ));
                }
            }
            let mut added = false;
            for center in pending.into_values() {
                if let Some(trim) = &self.protected_band
                    && !trim.separated(place_band(center), self.dec)?
                {
                    continue;
                }
                for shift in self.shifts() {
                    added |= self.free_point([center[0] + shift[0], center[1] + shift[1]])?;
                }
            }
            if !added {
                return Err(failure(
                    "coordinate precision cannot meet the requested chord tolerance",
                ));
            }
        }
        Err(failure(
            "face refinement reached its deterministic subdivision limit",
        ))
    }
}

// A cylinder with no edge limit whose trim is an intersection or spline curve. A
// circle or straight trim runs along the chart, and its grid stays as it is.
fn ruled(model: &Model, face: FaceId, chart: &Chart, options: &MeshOptions) -> bool {
    matches!(
        chart.surface,
        Surface::Cylinder(_) | Surface::EllipticCylinder(_)
    ) && options.max_edge_length.is_none()
        && model.face(face).loops.iter().any(|boundary| {
            matches!(model.loop_(*boundary), Loop::Coedges(coedges) if coedges.iter().any(|coedge| {
                let edge = model.edge(model.coedge(*coedge).edge);
                matches!(
                    model.geom().curve(edge.curve),
                    Curve::Intersection(_) | Curve::BSpline(_)
                )
            }))
        })
}

/// The chart rectangle that a face lies in, from its border's chords and the
/// places of its loose vertices.
///
/// A border that winds round a cone has the cone's point inside it, whether or not
/// the face names that point. It lies beyond every sample of the border.
fn chart_bounds(chart: &Chart, segments: &[Segment], projected: &[Uv]) -> [[f64; 2]; 2] {
    std::array::from_fn(|i| {
        if chart.periodic[i] {
            return [0.0, 1.0];
        }
        // A chart cut down to a patch that does not turn has no pole inside it.
        if i == 1 && chart.periodic[0] && matches!(chart.surface, Surface::Sphere(_)) {
            return [-0.25, 0.25];
        }
        let values = || projected.iter().map(|uv| uv[i]);
        let low = values().fold(f64::INFINITY, f64::min);
        let high = values().fold(f64::NEG_INFINITY, f64::max);
        if i == 1 && matches!(chart.surface, Surface::Cone(_)) {
            let turns: f64 = segments.iter().map(|(a, b, _, _)| b[0] - a[0]).sum();
            // A face that names the point has a sample there, to its rounding.
            let named = low.abs().min(high.abs()) <= low.abs().max(high.abs()) * 1e-12;
            if turns.abs() > 0.5 && !named {
                return [low.min(0.0), high.max(0.0)];
            }
        }
        [low, high]
    })
}

fn face_mesh(
    model: &Model,
    face_id: FaceId,
    chart: &Chart,
    draft: &mut FaceDraft<'_>,
    plan: Plan<'_>,
    prior_chords: &BTreeSet<(usize, usize)>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let Plan {
        options,
        level,
        capture_lower,
        ..
    } = plan;
    let face = model.face(face_id);
    let fixed = chart.fixed.as_ref();
    let mut sense = fixed.map_or(face.sense, |trim| trim.sense);
    let lower_rail = if face.loops.len() == 1
        && matches!(
            chart.surface,
            Surface::BSpline(SplineSupport::RollingPipe(_))
        ) {
        catallax_topology::partial_pipe_rows(model, face_id, dec)?.map(|rows| rows[0].0)
    } else {
        None
    };
    let mut segments = Vec::new();
    let mut trim_error = Rational::zero();
    let mut projected = Vec::new();
    let mut parameters = BTreeMap::new();
    let goal = options.chord_tolerance.mul_pow2(-6).to_f64_nearest();
    let mut project = |index, seed, dec: &mut Decider| -> Result<Uv, Refusal> {
        let position = draft.mesh.positions[index];
        if let Some(spline) = chart.spline() {
            if let Some(&uv) = parameters.get(&index) {
                return Ok(uv);
            }
            let uv = spline.project(position, seed, goal, dec)?;
            parameters.insert(index, uv);
            Ok(uv)
        } else {
            Ok(chart.place(index, position))
        }
    };
    for &l in &face.loops {
        match model.loop_(l) {
            Loop::Vertex(v) => projected.push(project(draft.vertices[v], None, dec)?),
            Loop::Coedges(cs) => {
                let mut previous = None;
                for &c in cs {
                    let c = model.coedge(c);
                    let edge = &draft.mesh.edges[draft.edges[&c.edge]];
                    if chart.spline().is_some() && level != FaceLevel::Preview {
                        trim_error = trim_error.max(edge.max_chord_error.clone());
                    }
                    let trim = chart.trim(c.edge);
                    if let Some(fixed) = fixed {
                        let trim = trim.ok_or_else(|| failure("fixed face lost a checked trim"))?;
                        let mut params = fixed.points(trim);
                        if params.len() != edge.vertices.len() {
                            return Err(failure("fixed face and edge station counts disagree"));
                        }
                        let axis = 1 - trim.fixed.0;
                        let forward = trim.ends[0][axis] < trim.ends[1][axis];
                        let mut next = || {
                            if forward {
                                params.next()
                            } else {
                                params.next_back()
                            }
                        };
                        let mut a = next().expect("fixed row begins");
                        for &[first, last] in edge.vertices.array_windows::<2>() {
                            let b = next().expect("fixed row and edge station counts agree");
                            projected.extend([a, b]);
                            segments.push(if c.sense == Sense::Same {
                                (a, b, first, last)
                            } else {
                                (b, a, last, first)
                            });
                            a = b;
                        }
                        continue;
                    }
                    let first_segment = segments.len();
                    let mut parameter = |index, seed, dec: &mut Decider| {
                        let Some(trim) = trim else {
                            return project(index, seed, dec);
                        };
                        if Some(&index) == edge.vertices.first() {
                            return Ok(trim.ends[0]);
                        }
                        if Some(&index) == edge.vertices.last() {
                            return Ok(trim.ends[1]);
                        }
                        let mut uv = project(index, seed, dec)?;
                        uv[trim.fixed.0] = trim.fixed.1;
                        Ok(uv)
                    };
                    for pair in edge.vertices.windows(2) {
                        let pair = if c.sense == Sense::Same {
                            [pair[0], pair[1]]
                        } else {
                            [pair[1], pair[0]]
                        };
                        let a = parameter(pair[0], previous, dec)?;
                        let b = align(parameter(pair[1], Some(a), dec)?, a, chart.periodic);
                        previous = Some(b);
                        projected.extend([a, b]);
                        segments.push((a, b, pair[0], pair[1]));
                    }
                    if lower_rail == Some(c.edge) {
                        // The lower rail's coedge bounds the interior above it.
                        // The topological sense is not the rational chart sense.
                        let rail = &segments[first_segment..];
                        let forward = rail.first().is_some_and(|(a, b, _, _)| a[0] < b[0]);
                        let order = if forward {
                            Ordering::Less
                        } else {
                            Ordering::Greater
                        };
                        if rail.is_empty()
                            || rail.iter().any(|(a, b, _, _)| {
                                a[1] != 0.0 || b[1] != 0.0 || a[0].partial_cmp(&b[0]) != Some(order)
                            })
                        {
                            return Err(failure(
                                "open pipe lower rail has no consistent chart direction",
                            ));
                        }
                        sense = if forward {
                            Sense::Same
                        } else {
                            Sense::Reversed
                        };
                    }
                }
            }
        }
    }
    if let Some(trim) = fixed.filter(|trim| trim.apex) {
        let u = *trim.axes[0].last().expect("fixed chart has columns");
        let mut ends = segments
            .iter()
            .flat_map(|&(a, b, first, last)| [(a, first), (b, last)])
            .filter(|(uv, _)| uv[0].to_bits() == u.to_bits())
            .map(|(_, index)| index);
        let apex = ends
            .next()
            .ok_or_else(|| failure("collapsed trim has no apex"))?;
        if ends.any(|index| index != apex) {
            return Err(failure("collapsed trim rails do not meet at one apex"));
        }
        for &[a, b] in trim.axes[1].array_windows::<2>() {
            let (a, b) = if sense == Sense::Same { (a, b) } else { (b, a) };
            segments.push(([u, a], [u, b], apex, apex));
        }
    }
    let band =
        if chart.spline().is_some() && chart.periodic == [true, false] && face.loops.len() == 2 {
            Some(BandCut::open(&mut segments)?)
        } else {
            None
        };
    let sense = band.map_or(sense, |band| band.sense);
    let bounds = chart_bounds(chart, &segments, &projected);
    if bounds
        .iter()
        .any(|b| !b[0].is_finite() || !b[1].is_finite() || b[0] >= b[1])
    {
        return Err(failure(
            "face has no finite two-dimensional parameter region",
        ));
    }
    let hessian = if chart.spline().is_some() {
        std::array::from_fn(|_| Rational::zero())
    } else {
        chart
            .hessian(bounds[1][0].abs().max(bounds[1][1].abs()), dec)?
            .into_owned()
    };
    let is_ruled = ruled(model, face_id, chart, options);
    // Spade uses one metric per face. Scale its second coordinate by the
    // physical speeds while evaluating and certifying in the original chart.
    let protect_band = band.is_some()
        && matches!(
            chart.surface,
            Surface::BSpline(SplineSupport::RollingSaddle(_))
        );
    let stretch = chart.spline().map_or(1.0, |spline| {
        if fixed.is_some() {
            return spline.exact_metric_stretch();
        }
        // Refinement can put several samples on the same UV line. A rounded
        // metric product can turn them into a facet with no parameter area.
        if spline.has_normal_cover() {
            spline.exact_metric_stretch()
        } else {
            spline.triangulation_stretch()
        }
    });
    let mut builder = FaceBuilder {
        chart,
        options,
        band,
        collapsed_station: chart.collapsed_station(),
        ruled: is_ruled,
        stretch,
        unproved: level == FaceLevel::Preview && chart.spline().is_some() && !protect_band,
        positions: &mut draft.mesh.positions,
        rails: draft.rails,
        wishes: &draft.wishes,
        cdt: Cdt::new(),
        canonical: BTreeMap::new(),
        errors: Vec::new(),
        filtered_errors: Vec::new(),
        interior_left: BTreeSet::new(),
        collar_edges: BTreeSet::new(),
        protected_band: None,
        prior_chords,
        bounds,
        filtered_hessian: hessian.each_ref().map(Interval::from_rational),
        hessian,
        seeds: None,
        dec,
    };
    builder.boundary(&segments, sense)?;
    if fixed.is_none() {
        builder.grid()?;
    }
    let lower = capture_lower.then_some(&mut draft.lower);
    let (triangles, max_chord_error, max_aspect_ratio, max_angular_deviation) =
        builder.finish(face_id, sense, lower).map_err(|mut e| {
            e.detail = format!("face {}: {}", face_id.index(), e.detail);
            e
        })?;
    for variant in draft.lower.iter_mut().flatten() {
        variant.chord = variant.chord.clone().max(trim_error.clone());
    }
    let start = draft.mesh.triangles.len();
    if fixed.is_some() && options.angular_deviation.is_some() {
        draft
            .mesh
            .unavailable_controls
            .push(crate::UnavailableControl {
                face: face_id,
                control: crate::MeshControl::AngularDeviation,
                reason: "the fixed chart certifies position, not normal variation",
            });
    }
    if fixed.is_some()
        && let Some(limit) = &options.max_edge_length
    {
        let squared = limit * limit;
        if triangles.iter().any(|triangle| {
            (0..3).any(|i| {
                let [a, b] = [i, (i + 1) % 3].map(|j| draft.mesh.positions[triangle.vertices[j]]);
                crate::controls::length_squared(a, b) > squared
            })
        }) {
            draft
                .mesh
                .unavailable_controls
                .push(crate::UnavailableControl {
                    face: face_id,
                    control: crate::MeshControl::EdgeLength,
                    reason: "the fixed chart is refined for chord error only",
                });
        }
    }
    draft.mesh.triangles.extend(triangles);
    if options
        .max_aspect_ratio
        .as_ref()
        .is_some_and(|limit| max_aspect_ratio > *limit)
    {
        draft
            .mesh
            .unavailable_controls
            .push(crate::UnavailableControl {
                face: face_id,
                control: crate::MeshControl::AspectRatio,
                reason: "the certified aspect-ratio bound exceeds the requested limit",
            });
    }
    draft.mesh.faces.push(FaceMesh {
        face: face_id,
        triangles: start..draft.mesh.triangles.len(),
        max_chord_error: max_chord_error.max(trim_error),
        max_aspect_ratio: (level != FaceLevel::Preview).then_some(max_aspect_ratio),
        max_angular_deviation,
    });
    Ok(())
}

fn compact(mesh: &mut Mesh) {
    let mut used = vec![false; mesh.positions.len()];
    for t in &mesh.triangles {
        for &v in &t.vertices {
            used[v] = true;
        }
    }
    for e in &mesh.edges {
        for &v in &e.vertices {
            used[v] = true;
        }
    }
    let mut remap = vec![0; used.len()];
    let mut next = 0;
    mesh.positions.retain(|_| {
        let keep = used[next];
        next += 1;
        keep
    });
    let mut count = 0;
    for (i, used) in used.into_iter().enumerate() {
        if used {
            remap[i] = count;
            count += 1;
        }
    }
    for t in &mut mesh.triangles {
        for v in &mut t.vertices {
            *v = remap[*v];
        }
    }
    for e in &mut mesh.edges {
        for v in &mut e.vertices {
            *v = remap[*v];
        }
    }
}

pub(crate) fn check_closed(mesh: &Mesh) -> Result<(), Refusal> {
    check_boundary(&mesh.triangles, &BTreeSet::new())
}

#[cfg(test)]
pub(crate) fn check_surface(model: &Model, body: BodyId, mesh: &Mesh) -> Result<(), Refusal> {
    check_surface_faces(model, model.faces_of_body(body), mesh)
}

pub(crate) fn check_surface_faces(
    model: &Model,
    faces: impl IntoIterator<Item = FaceId>,
    mesh: &Mesh,
) -> Result<(), Refusal> {
    let mut uses = BTreeMap::<EdgeId, usize>::new();
    for face in faces {
        for boundary in &model.face(face).loops {
            if let Loop::Coedges(coedges) = model.loop_(*boundary) {
                for coedge in coedges {
                    *uses.entry(model.coedge(*coedge).edge).or_default() += 1;
                }
            }
        }
    }
    let traces: BTreeMap<_, _> = mesh
        .edges
        .iter()
        .map(|edge| (edge.edge, &edge.vertices))
        .collect();
    let mut boundary = BTreeSet::new();
    for (edge, count) in uses {
        if count != 1 {
            continue;
        }
        let Some(vertices) = traces.get(&edge).filter(|vertices| vertices.len() >= 2) else {
            return Err(failure("a surface B-rep boundary has no mesh polyline"));
        };
        for ends in vertices.windows(2) {
            boundary.insert((ends[0].min(ends[1]), ends[0].max(ends[1])));
        }
    }
    check_boundary(&mesh.triangles, &boundary)
}

fn check_boundary(
    triangles: &[Triangle],
    boundary: &BTreeSet<(usize, usize)>,
) -> Result<(), Refusal> {
    let mut uses = BTreeMap::<(usize, usize), (usize, i32)>::new();
    for t in triangles {
        for i in 0..3 {
            let (a, b) = (t.vertices[i], t.vertices[(i + 1) % 3]);
            let entry = uses.entry((a.min(b), a.max(b))).or_default();
            entry.0 += 1;
            entry.1 += if a < b { 1 } else { -1 };
        }
    }
    if uses.iter().any(|(edge, &(n, winding))| {
        if boundary.contains(edge) {
            n != 1
        } else {
            n != 2 || winding != 0
        }
    }) || boundary.iter().any(|edge| !uses.contains_key(edge))
    {
        return Err(failure(
            "periodic or trimmed triangulation did not close consistently",
        ));
    }
    Ok(())
}

/// Whether one loop of three finite arcs bounds this face, each on a great circle
/// of its sphere. This only chooses a meshing algorithm, so another trim stays
/// valid and an inconclusive comparison keeps the general route.
fn great_circle_sector(model: &Model, face: FaceId, sphere: &Sphere, dec: &mut Decider) -> bool {
    let [boundary] = model.face(face).loops.as_slice() else {
        return false;
    };
    let Loop::Coedges(coedges) = model.loop_(*boundary) else {
        return false;
    };
    if coedges.len() != 3 {
        return false;
    }
    let radius_sq = sphere.radius.square();
    let mut equal = |a: &Real, b: &Real| matches!(dec.sign(&(a - b)), Outcome::ProvenCoincident(_));
    coedges.iter().all(|&coedge| {
        let edge = model.edge(model.coedge(coedge).edge);
        let Curve::Circle(circle) = model.geom().curve(edge.curve) else {
            return false;
        };
        edge.start.is_some()
            && edge.end.is_some()
            && equal(&circle.center.x, &sphere.center.x)
            && equal(&circle.center.y, &sphere.center.y)
            && equal(&circle.center.z, &sphere.center.z)
            && equal(&circle.radius_sq, &radius_sq)
    })
}

/// The local frame and bounding hemispheres of one convex corner of a sphere.
struct ConvexCorner {
    axis: Vector3,
    ref_dir: Vector3,
    planes: [Vector3; 3],
}

/// Proves that a face passing [`great_circle_sector`] is the positive cone of
/// its three corner rays. This only chooses a meshing algorithm, so a negative or
/// inconclusive sign keeps the general route, as the same arcs around any other
/// region must.
///
/// Travel along an arc turns about `m`, the carrier normal when travel follows
/// the curve. Seen from outside the sphere, `m` points to the left of travel. For
/// an arc from ray `s` to ray `e`, both on the carrier, `m . (s x e) > 0` makes it
/// the minor arc and `m` a positive multiple of `s x e`. With each opposite ray on
/// the left, the three left hemispheres meet exactly in the rays' positive cone,
/// which the three minor arcs bound. Material lies left of the loop on a face with
/// the surface's sense, so the face is that cone and not its complement.
fn convex_corner(
    model: &Model,
    face: FaceId,
    sphere: &Sphere,
    dec: &mut Decider,
) -> Option<ConvexCorner> {
    let definition = model.face(face);
    let [boundary] = definition.loops.as_slice() else {
        return None;
    };
    let Loop::Coedges(coedges) = model.loop_(*boundary) else {
        return None;
    };
    let [first, second, third] = coedges.as_slice() else {
        return None;
    };
    if definition.sense != Sense::Same {
        return None;
    }
    let arc = |coedge| {
        let coedge = model.coedge(coedge);
        let edge = model.edge(coedge.edge);
        let Curve::Circle(circle) = model.geom().curve(edge.curve) else {
            return None;
        };
        let (from, to) = if coedge.sense == Sense::Same {
            (edge.start?, edge.end?)
        } else {
            (edge.end?, edge.start?)
        };
        let normal = if coedge.sense == edge.sense {
            circle.normal.clone()
        } else {
            circle.normal.scaled(&Real::from(-1))
        };
        Some((from, to, normal))
    };
    let arcs = [arc(*first)?, arc(*second)?, arc(*third)?];
    let starts = arcs.each_ref().map(|arc| arc.0);
    if starts[0] == starts[1]
        || starts[1] == starts[2]
        || starts[2] == starts[0]
        || (0..3).any(|i| arcs[i].1 != starts[(i + 1) % 3])
    {
        return None;
    }
    let rays = starts.map(|vertex| {
        model
            .geom()
            .position(model.vertex(vertex).point)
            .minus(&sphere.center)
    });
    let mut zero = |x: Real| matches!(dec.sign(&x), Outcome::ProvenCoincident(_));
    for i in 0..3 {
        let normal = &arcs[i].2;
        if !zero(normal.dot(&rays[i])) || !zero(normal.dot(&rays[(i + 1) % 3])) {
            return None;
        }
    }
    let mut positive = |x: Real| matches!(dec.sign(&x), Outcome::Proven(StrictSign::Positive));
    if !positive(rays[0].dot(&rays[1].cross(&rays[2]))) {
        return None;
    }
    for i in 0..3 {
        let [start, end, opposite] = std::array::from_fn(|k| &rays[(i + k) % 3]);
        let normal = &arcs[i].2;
        if !positive(normal.dot(&start.cross(end))) || !positive(normal.dot(opposite)) {
            return None;
        }
    }
    // Vertex handles fix one order. In any order, the mixed-sign coordinates of
    // `a - b + c` in the independent ray basis keep both poles out of the cone,
    // and none of them is zero, so neither pole lies on a boundary plane.
    let mut ordered: [_; 3] = std::array::from_fn(|i| (starts[i], &rays[i]));
    ordered.sort_unstable_by_key(|(vertex, _)| *vertex);
    let [(_, a), (_, b), (_, c)] = ordered;
    let axis = a.minus(b).plus(c);
    let ref_dir = axis.cross(a);
    let [(_, _, x), (_, _, y), (_, _, z)] = arcs;
    Some(ConvexCorner {
        axis,
        ref_dir,
        planes: [x, y, z],
    })
}

/// The curves that bound a face of a sphere, by the equations of their
/// carriers or by a box round them.
struct Carriers {
    equations: Vec<Vec<RealPoly>>,
    hulls: Vec<[Ball; 3]>,
}

impl Carriers {
    /// About how far the nearer pole lies from the curves, or none when it is
    /// not proved to lie off them. The distance to a carrier is its value over
    /// its gradient, and it only ranks charts.
    fn clearance(&self, chart: &Chart, dec: &Decider) -> Result<Option<f64>, Refusal> {
        const STEPS: f64 = 1_048_576.0;
        let step = Ball::from_rational(&Rational::one().mul_pow2(-20), chart::BITS);
        let mut nearest = f64::INFINITY;
        for pole in [[0.0, -0.25], [0.0, 0.25]] {
            let pole = chart.evaluate(pole, dec)?;
            for hull in &self.hulls {
                let gap = |i: usize| {
                    let [h, p] = [&hull[i], &pole[i]];
                    (&h.lo() - &p.hi()).max(&p.lo() - &h.hi())
                };
                let gap = gap(0).max(gap(1)).max(gap(2));
                if gap <= Rational::zero() {
                    return Ok(None);
                }
                nearest = nearest.min(gap.to_f64_nearest());
            }
            for equations in &self.equations {
                let mut distance = None::<f64>;
                for equation in equations {
                    let value = equation.eval_ball(&pole, dec)?;
                    if value.contains_zero() {
                        continue;
                    }
                    let mut slope = 0.0_f64;
                    for axis in 0..3 {
                        let mut beside = pole.clone();
                        beside[axis] = &beside[axis] + &step;
                        let rise = equation.eval_ball(&beside, dec)?.mid() - value.mid();
                        slope = libm::hypot(slope, rise.to_f64_nearest() * STEPS);
                    }
                    let off = value.mid().to_f64_nearest().abs() / slope.max(f64::MIN_POSITIVE);
                    distance = Some(distance.map_or(off, |far| far.max(off)));
                }
                let Some(distance) = distance else {
                    return Ok(None);
                };
                nearest = nearest.min(distance);
            }
        }
        Ok(Some(nearest))
    }
}

/// Quaternions that turn a sphere's axis to directions all round it, the
/// axis as it is first.
const SPHERE_TURNS: [[i64; 4]; 13] = [
    [1, 0, 0, 0],
    [1, 1, 1, 1],
    [1, 2, 4, 16],
    [1, 1, 0, 0],
    [1, 0, 1, 0],
    [2, 1, 1, 0],
    [2, 1, -1, 0],
    [2, -1, 1, 0],
    [2, -1, -1, 0],
    [2, 1, 0, 0],
    [2, -1, 0, 0],
    [2, 0, 1, 0],
    [2, 0, -1, 0],
];

fn regular_chart(
    model: &Model,
    face: FaceId,
    options: &MeshOptions,
    dec: &mut Decider,
) -> Result<Chart, Refusal> {
    let surface = model.geom().surface(model.face(face).surface);
    let Surface::Sphere(sphere) = surface else {
        return Chart::new(surface, dec);
    };
    let curves = model
        .face(face)
        .loops
        .iter()
        .flat_map(|l| match model.loop_(*l) {
            Loop::Coedges(cs) => cs
                .iter()
                .map(|c| model.edge(model.coedge(*c).edge).curve)
                .collect(),
            Loop::Vertex(_) => Vec::new(),
        });
    let mut equations = Vec::new();
    let mut hulls = Vec::new();
    for c in curves {
        let curve = model.geom().curve(c);
        if let Some(carrier) = curve.equations(model.geom()) {
            equations.push(carrier);
        } else if let Curve::BSpline(spline) = curve {
            // Positive weights enclose the entire rail in its control hull.
            // The sphere chart only needs both pole points outside that hull.
            let mut hull: Option<[Ball; 3]> = None;
            for p in spline.controls() {
                let p = [
                    dec.enclose_at(&p.x, chart::BITS)?,
                    dec.enclose_at(&p.y, chart::BITS)?,
                    dec.enclose_at(&p.z, chart::BITS)?,
                ];
                hull = Some(hull.map_or_else(
                    || p.clone(),
                    |old| std::array::from_fn(|i| old[i].hull(&p[i])),
                ));
            }
            hulls.push(hull.expect("nonempty spline control hull"));
        } else {
            return Err(failure(
                "sphere pole separation requires a finite parametric boundary solver",
            ));
        }
    }
    if equations.is_empty() && hulls.is_empty() {
        return Chart::new(surface, dec);
    }
    let carriers = Carriers { equations, hulls };
    let sector =
        options.angular_deviation.is_some() && great_circle_sector(model, face, sphere, dec);
    if sector && let Some(corner) = convex_corner(model, face, sphere, dec) {
        let mut local = sphere.clone();
        local.axis = corner.axis;
        local.ref_dir = corner.ref_dir;
        let mut chart = Chart::new(&Surface::Sphere(local), dec)?;
        if carriers.clearance(&chart, dec)?.is_some() {
            let [x, y, z] = corner
                .planes
                .each_ref()
                .map(|normal| crate::evaluate::unit(normal, dec));
            chart.great_circle_sector = true;
            chart.corner_planes = Some([x?, y?, z?]);
            return Ok(chart);
        }
    }
    // Longitudes crowd together at a pole. A border that comes nearer to one
    // than its own samples are apart runs there through many of them in one
    // chord, and no point put in by longitude and latitude makes that good. The
    // first chart with more room than that is taken, or else the roomiest.
    let radius = sphere.radius.to_f64();
    let apart = options
        .angular_deviation
        .as_ref()
        .map_or(f64::INFINITY, |angle| {
            radius * angle.to_f64_nearest() * std::f64::consts::TAU / 16.0
        });
    let room = apart.min(libm::sqrt(
        radius * options.chord_tolerance.to_f64_nearest(),
    ));
    let mut best = None::<(f64, Chart)>;
    let spread = SPHERE_TURNS.map(|turn| turn.map(Rational::from_i64));
    let more = (3..options.max_vertices.min(
        (carriers.equations.len() + carriers.hulls.len())
            .saturating_mul(64)
            .saturating_add(1),
    ))
        .map(|choice| {
            let k = Rational::from_i64(choice as i64);
            let square = &k * &k;
            [Rational::one(), k, square.clone(), &square * &square]
        });
    for (index, [w, x, y, z]) in spread.into_iter().chain(more).enumerate() {
        dec.check_deadline()?;
        if index >= SPHERE_TURNS.len() && best.is_some() {
            break;
        }
        let rotation = catallax_shapes::Rotation::from_quaternion(w, x, y, z)?;
        let mut candidate = sphere.clone();
        candidate.axis = rotation.apply(&sphere.axis);
        candidate.ref_dir = rotation.apply(&sphere.ref_dir);
        let mut chart = Chart::new(&Surface::Sphere(candidate), dec)?;
        let Some(clearance) = carriers.clearance(&chart, dec)? else {
            continue;
        };
        chart.great_circle_sector = sector;
        if clearance >= room {
            return Ok(chart);
        }
        if best.as_ref().is_none_or(|(most, _)| clearance > *most) {
            best = Some((clearance, chart));
        }
    }
    if let Some((_, chart)) = best {
        return Ok(chart);
    }
    Err(failure(
        "no sphere chart poles separated from the boundary carriers within the vertex budget",
    ))
}

fn spline_chart(surface: &Surface) -> Option<&SplineSupport> {
    match surface {
        Surface::BSpline(
            support @ (SplineSupport::BezierExtrusion(_)
            | SplineSupport::EllipticOffset(_)
            | SplineSupport::LinearFillet(_)
            | SplineSupport::ObliqueDraft(_)
            | SplineSupport::RationalPatch(_)
            | SplineSupport::RationalAtlas(_)
            | SplineSupport::RollingPipe(_)
            | SplineSupport::RollingSphere(_)
            | SplineSupport::SplineFillet(_)),
        ) => Some(support),
        Surface::BSpline(
            support @ (SplineSupport::RollingEnvelope(_) | SplineSupport::RollingMitre(_)),
        ) => Some(support),
        Surface::BSpline(support @ SplineSupport::RollingSaddle(saddle))
            if !matches!(
                saddle.definition().law().ring,
                catallax_shapes::SaddleRing::Crossing { .. }
            ) =>
        {
            Some(support)
        }
        _ => None,
    }
}

#[derive(Clone, Copy)]
struct Plan<'a> {
    options: &'a MeshOptions,
    level: FaceLevel,
    capture_lower: bool,
    spans: crate::Spans,
}

pub(crate) fn shared_spline_preview(
    model: &Model,
    body: BodyId,
    options: &crate::PreviewOptions,
    dec: &mut Decider,
) -> Option<Result<crate::PreviewMesh, Refusal>> {
    let source = model;
    let expansion = source
        .chart_expansion(body)
        .filter(|cover| cover.needs_cells());
    let prepared =
        expansion.and_then(|cover| crate::rational_atlas::expanded_surface(source, body, cover));
    let (model, body) = prepared.as_ref().map_or_else(
        || (source, expansion.map_or(body, |cover| cover.body())),
        |(model, body)| (model, *body),
    );
    let faces = model.faces_of_body(body);
    let mut found_spline = false;
    for face in faces {
        let surface = model.geom().surface(model.face(face).surface);
        // Junction previews keep the same chord-only options on their
        // neighbouring faces as on the fixed charts themselves.
        if matches!(
            surface,
            Surface::BSpline(SplineSupport::RollingEnvelope(_) | SplineSupport::RollingMitre(_))
        ) {
            return None;
        }
        if matches!(surface, Surface::BSpline(_)) {
            spline_chart(surface)?;
            found_spline = true;
        }
    }
    if !found_spline {
        return None;
    }
    let options = MeshOptions {
        chord_tolerance: options.chord_tolerance.clone(),
        angular_deviation: options.angular_deviation.clone(),
        max_vertices: options.max_vertices,
        max_edge_length: None,
        max_aspect_ratio: None,
    };
    Some(
        build_junction(
            model,
            body,
            Plan {
                options: &options,
                level: FaceLevel::Preview,
                capture_lower: false,
                spans: crate::Spans::Whole,
            },
            None,
            dec,
        )
        .and_then(|(mut mesh, _)| {
            if let Some(cover) = expansion {
                crate::rational_atlas::remap(source, cover, &mut mesh)?;
            }
            Ok(crate::PreviewMesh::from_mesh(mesh))
        }),
    )
}

pub(crate) fn build(
    model: &Model,
    body: BodyId,
    options: &MeshOptions,
    edit: Option<crate::reuse::Edit<'_, '_>>,
    spans: crate::Spans,
    dec: &mut Decider,
) -> Answered<Mesh> {
    prepare(model, body, options, edit, false, None, spans, dec)?.emit(model, FaceLevel::Proven)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn prepare(
    model: &Model,
    body: BodyId,
    options: &MeshOptions,
    edit: Option<crate::reuse::Edit<'_, '_>>,
    capture_lower: bool,
    profile: Option<&mut Vec<crate::FacePreflight>>,
    spans: crate::Spans,
    dec: &mut Decider,
) -> Result<MeshSchedule, Refusal> {
    let faces = model.faces_of_body(body);
    let use_spline_charts = faces.iter().all(|&face| {
        let surface = model.geom().surface(model.face(face).surface);
        !matches!(surface, Surface::BSpline(_)) || spline_chart(surface).is_some()
    });
    let junction = if use_spline_charts {
        None
    } else {
        crate::junction::prepare(model, &faces, options, dec)?
    };
    let previous = edit
        .as_ref()
        .and_then(|edit| edit.previous)
        .filter(|_| {
            !faces.is_empty()
                && faces.iter().all(|&face| {
                    !matches!(
                        model.geom().surface(model.face(face).surface),
                        Surface::BSpline(
                            SplineSupport::EllipticOffset(_) | SplineSupport::ObliqueDraft(_)
                        )
                    )
                })
        })
        .map(|input| crate::reuse::Previous::new(input, dec))
        .transpose()?;
    prepare_junction(
        model,
        body,
        Plan {
            options,
            level: FaceLevel::Proven,
            capture_lower,
            spans,
        },
        junction,
        ScheduleOutput {
            previous: previous.as_ref(),
            cached: edit.and_then(|edit| edit.capture),
            profile,
        },
        dec,
    )
}

pub(crate) fn build_position(
    model: &Model,
    body: BodyId,
    options: &MeshOptions,
    dec: &mut Decider,
) -> Result<(Mesh, catallax_numbers::MarkLog), Refusal> {
    if let Some(expansion) = model
        .chart_expansion(body)
        .filter(|cover| cover.needs_cells())
    {
        let (mut mesh, marks) = build_position(model, expansion.body(), options, dec)?;
        crate::rational_atlas::remap(model, expansion, &mut mesh)?;
        return Ok((mesh, marks));
    }
    let faces = model.faces_of_body(body);
    let junction = crate::junction::prepare_position(model, &faces, options, dec)?;
    build_junction(
        model,
        body,
        Plan {
            options,
            level: FaceLevel::Bounded,
            capture_lower: false,
            spans: crate::Spans::Whole,
        },
        Some(junction),
        dec,
    )
}

fn build_junction(
    model: &Model,
    body: BodyId,
    plan: Plan<'_>,
    junction: Option<crate::junction::Junction>,
    dec: &mut Decider,
) -> Result<(Mesh, catallax_numbers::MarkLog), Refusal> {
    let answer = prepare_junction(model, body, plan, junction, ScheduleOutput::default(), dec)?
        .emit(model, FaceLevel::Proven)?;
    Ok((answer.value, answer.marks))
}

#[derive(Default)]
struct ScheduleOutput<'a, 'b> {
    previous: Option<&'a crate::reuse::Previous<'a>>,
    cached: Option<&'b mut crate::reuse::Capture>,
    profile: Option<&'b mut Vec<crate::FacePreflight>>,
}

/// Whether a face has one of these edges.
fn borders(model: &Model, face: FaceId, edges: &BTreeSet<EdgeId>) -> bool {
    !edges.is_empty()
        && model.face(face).loops.iter().any(|&boundary| {
            matches!(model.loop_(boundary), Loop::Coedges(uses)
                if uses.iter().any(|&id| edges.contains(&model.coedge(id).edge)))
        })
}

fn prepare_junction(
    model: &Model,
    body: BodyId,
    plan: Plan<'_>,
    junction: Option<crate::junction::Junction>,
    mut output: ScheduleOutput<'_, '_>,
    dec: &mut Decider,
) -> Result<MeshSchedule, Refusal> {
    let options = plan.options;
    let faces = model.faces_of_body(body);
    let junction = junction.unwrap_or_default();
    let FaceInputs {
        mut boundaries,
        mut charts,
        junction,
    } = prepare_face_inputs(model, body, &faces, options, junction, plan.spans, dec)?;
    // A face that asks for finer edges is built again, with every other face
    // at those edges. The rest keep their triangles.
    let mut kept = BTreeMap::<FaceId, FaceResult>::new();
    let mut reused = BTreeMap::new();
    // By shared sample, and a sample stays where it is when others are added.
    let mut enclosures = BTreeMap::new();
    let assembly = loop {
        let mut assembly = Assembly::new(&boundaries);
        let mut removed = 0;
        // Every face says which chords it needs split before any is split, so
        // that a face with many neighbours, such as the cap of a gear, is built
        // again once and not once for each of them. A face on an edge that is to
        // be sampled again waits for the new samples.
        let mut coarse = BTreeSet::new();
        let mut waiting = BTreeSet::new();
        for &face in &faces {
            if borders(model, face, &waiting) {
                continue;
            }
            if let Some(mut result) = kept.remove(&face) {
                assembly.renumber(&mut result);
                let unused = result.uncompacted - result.positions.len();
                if assembly.push(result)? {
                    removed += unused;
                    continue;
                }
            }
            let start = output.profile.as_ref().map(|_| {
                (
                    std::time::Instant::now(),
                    catallax_numbers::current_operation_work().used,
                )
            });
            let mut local_options = charts
                .get(&face)
                .and_then(|chart| chart.chord_goal.as_ref())
                .map(|chord| MeshOptions {
                    chord_tolerance: chord.clone(),
                    ..options.clone()
                });
            if removed != 0 {
                local_options
                    .get_or_insert_with(|| options.clone())
                    .max_vertices -= removed;
            }
            let options = local_options.as_ref().unwrap_or(options);
            let earlier = output
                .previous
                .map(|previous| {
                    previous.plan_face(model, face, &boundaries, &assembly, options, dec)
                })
                .transpose()?
                .flatten();
            if output.cached.is_some() {
                reused.insert(face, (options.clone(), earlier.is_some()));
            }
            if let Some(reuse) = earlier {
                let result = reuse.emit(dec)?;
                // Reuse copies compact positions. Keep the same resource allowance
                // for subsequent faces as when their predecessors were built.
                removed += result.uncompacted - result.positions.len();
                if !assembly.push(result)? {
                    return Err(failure("a cached face conflicts with the faces before it"));
                }
                continue;
            }
            let shared = Shared {
                model,
                boundaries: &boundaries,
                junction: Some(&junction),
                prior: assembly.prior(),
            };
            let untrusted = trims::untrusted_chords(model, face, &boundaries, dec)?;
            if !untrusted.is_empty() {
                waiting.extend(untrusted.iter().map(|&(edge, _)| edge));
                coarse.extend(untrusted);
                continue;
            }
            let edge_samples = boundaries.face_edge_samples(model, face);
            let mut draft = FaceDraft::new(&boundaries, assembly.base(), &mut enclosures);
            let plan = Plan { options, ..plan };
            if let Err(refusal) = build_face(shared, face, &mut charts, &mut draft, plan, dec) {
                // Finer edges help a face the accuracy stopped, not one that ran
                // out of work or was cancelled.
                if refusal.code != "mesh.precision-or-budget" {
                    return Err(refusal);
                }
                let chords = draft.wishes.take(model, face, &boundaries, dec)?;
                if chords.is_empty() {
                    return Err(refusal);
                }
                waiting.extend(chords.iter().map(|&(edge, _)| edge));
                coarse.extend(chords);
                continue;
            }
            let result = draft.finish(face, edge_samples, assembly.prior())?;
            if !assembly.push(result)? {
                return Err(failure(
                    "a face built in order conflicts with the faces before it",
                ));
            }
            if let (Some((start, work)), Some(profile)) = (start, &mut output.profile) {
                profile.retain(|entry| entry.face != face);
                profile.push(crate::FacePreflight {
                    face,
                    kind: model.geom().surface(model.face(face).surface).kind(),
                    elapsed: start.elapsed(),
                    work: catallax_numbers::current_operation_work().used - work,
                });
            }
        }
        if coarse.is_empty() {
            break assembly;
        }
        let split = boundaries.split(model, body, &charts, &coarse, options, dec)?;
        kept.extend(
            assembly
                .into_faces()
                .into_iter()
                .map(|face| (face.face, face)),
        );
        for &face in &faces {
            if borders(model, face, &split) {
                kept.remove(&face);
                if let Some(chart) = charts.get_mut(&face) {
                    chart.release();
                    trims::settle(model, face, chart, &boundaries);
                }
            }
        }
    };
    if let Some(capture) = &mut output.cached {
        for result in assembly.faces() {
            let (options, reused) = &reused[&result.face];
            capture.face(result, options, *reused);
        }
    }
    Ok(MeshSchedule {
        boundaries,
        assembly,
        surface: (model.body(body).kind == catallax_topology::BodyKind::Surface).then_some(faces),
    })
}

/// A proved face schedule. Body-space render buffers do not exist until emission.
pub(crate) struct MeshSchedule {
    boundaries: Boundaries,
    assembly: Assembly,
    surface: Option<Vec<FaceId>>,
}

impl MeshSchedule {
    pub(crate) fn point_counts(
        &self,
        level: FaceLevel,
        logical_face: impl Fn(FaceId) -> FaceId,
    ) -> BTreeMap<FaceId, usize> {
        self.assembly.point_counts(level, logical_face)
    }

    pub(crate) fn emit(self, model: &Model, level: FaceLevel) -> Answered<Mesh> {
        self.emit_selected(model, |_| level)
    }

    pub(crate) fn emit_selected(
        self,
        model: &Model,
        level: impl FnMut(FaceId) -> FaceLevel,
    ) -> Answered<Mesh> {
        let (mut mesh, marks) = self.assembly.finish_selected(self.boundaries, level);
        if let Some(faces) = self.surface {
            check_surface_faces(model, faces, &mesh)?;
        } else {
            check_closed(&mesh)?;
        }
        compact(&mut mesh);
        Ok(Answer { value: mesh, marks })
    }
}

struct FaceInputs {
    boundaries: Boundaries,
    charts: BTreeMap<FaceId, Chart>,
    junction: crate::junction::Junction,
}

fn prepare_face_inputs(
    model: &Model,
    body: BodyId,
    faces: &[FaceId],
    options: &MeshOptions,
    mut junction: crate::junction::Junction,
    spans: crate::Spans,
    dec: &mut Decider,
) -> Result<FaceInputs, Refusal> {
    let fitted = |face: FaceId| junction.contains(face);
    let mut charts = faces
        .iter()
        .filter(|&&f| !fitted(f))
        .map(|&f| {
            let chart = match spline_chart(model.geom().surface(model.face(f).surface)) {
                Some(support) => Chart::from_spline(model, f, support, options, spans, dec)?,
                _ => regular_chart(model, f, options, dec)?,
            };
            Ok((f, chart))
        })
        .collect::<Result<BTreeMap<_, _>, Refusal>>()?;
    constrain_lens_chord(model, &mut charts, options, dec)?;
    constrain_annular_chord(model, body, &mut charts, options, dec)?;
    for chart in charts.values_mut() {
        let Surface::BSpline(SplineSupport::EllipticOffset(spline)) = &chart.surface else {
            continue;
        };
        let Surface::EllipticCylinder(original) = spline.definition().original() else {
            unreachable!("checked elliptic sweep");
        };
        let radius = dec
            .enclose_at(
                &(&original.minor_sq.sqrt()
                    - spline.definition().distance()
                    - Real::from_rational(spline.bound().upper.clone())),
                chart::BITS,
            )?
            .lo();
        let height = dec.enclose_at(spline.height(), chart::BITS)?.lo();
        let goal = radius.min(height).mul_pow2(-4);
        if goal <= Rational::zero() {
            return Err(failure(
                "display needs a positive proved interior/height margin",
            ));
        }
        if goal < options.chord_tolerance {
            chart.chord_goal = Some(goal);
        }
    }
    for chart in charts.values() {
        if let Some(trim) = &chart.fixed {
            trim.seed_edges(model, chart, &mut junction.seeds, options, dec)?;
        }
    }
    let mut boundaries = edges::sample(model, body, &charts, Some(&junction), options, dec)?;
    let doubled = boundaries.doubled();
    if !doubled.is_empty() {
        boundaries.split(model, body, &charts, &doubled, options, dec)?;
    }
    for (&face, chart) in &mut charts {
        trims::settle(model, face, chart, &boundaries);
    }
    Ok(FaceInputs {
        boundaries,
        charts,
        junction,
    })
}

/// What every face of one body shares while it is built.
#[derive(Clone, Copy)]
struct Shared<'a> {
    model: &'a Model,
    boundaries: &'a Boundaries,
    junction: Option<&'a crate::junction::Junction>,
    prior: &'a BTreeSet<(usize, usize)>,
}

/// Builds one face into its draft. Only this face's chart may be narrowed.
fn build_face(
    shared: Shared<'_>,
    face: FaceId,
    charts: &mut BTreeMap<FaceId, Chart>,
    draft: &mut FaceDraft<'_>,
    plan: Plan<'_>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let Shared {
        model,
        boundaries,
        junction,
        prior,
    } = shared;
    let Plan { options, level, .. } = plan;
    if let Some(junction) = junction.filter(|junction| junction.contains(face)) {
        return junction.triangulate(face, draft, options, level == FaceLevel::Bounded);
    }
    if let Surface::Plane(plane) = &charts[&face].surface {
        return crate::planar::build(model, face, plane, draft, options, dec).map_err(|mut e| {
            e.detail = format!("face {}: {}", face.index(), e.detail);
            e
        });
    }
    if let Some(center) =
        crate::bounded::minor_angle_center(model, face, &charts[&face], boundaries, dec)?
    {
        charts.get_mut(&face).unwrap().restrict(1, center);
    }
    let chart = &charts[&face];
    let strip = matches!(
        chart.surface,
        Surface::Cylinder(_) | Surface::EllipticCylinder(_) | Surface::Cone(_) | Surface::Torus(_)
    ) && crate::ruled::build(model, face, chart, draft, options, dec)?;
    if strip {
        return Ok(());
    }
    let positions = draft.mesh.positions.len();
    match face_mesh(model, face, chart, draft, plan, prior, dec) {
        Err(error)
            if error.code == "mesh.precision-or-budget"
                && crate::periodic::eligible(model, face, chart, options) =>
        {
            draft.mesh.positions.truncate(positions);
            draft.lower = [None, None];
            crate::periodic::build(model, face, chart, draft, options, dec)
        }
        other => other,
    }
}

fn constrain_annular_chord(
    model: &Model,
    body: BodyId,
    charts: &mut BTreeMap<FaceId, Chart>,
    options: &MeshOptions,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if !charts.iter().any(|(&face, chart)| {
        model.face(face).sense == Sense::Reversed
            && matches!(
                chart.surface,
                Surface::BSpline(SplineSupport::ObliqueDraft(_))
            )
    }) {
        return Ok(());
    }
    let annulus = catallax_topology::DraftedCylinder::check(model, body, dec)?;
    let clearance = annulus
        .wall_clearance(dec)?
        .ok_or_else(|| failure("oblique annulus is missing a wall clearance bound"))?;
    let goal = dec.enclose_at(&clearance, chart::BITS)?.lo().mul_pow2(-3);
    if goal <= Rational::zero() {
        return Err(failure(
            "display needs positive proved annular wall clearance",
        ));
    }
    if goal < options.chord_tolerance {
        for chart in charts.values_mut() {
            chart.chord_goal = Some(goal.clone());
        }
    }
    Ok(())
}

fn constrain_lens_chord(
    model: &Model,
    charts: &mut BTreeMap<FaceId, Chart>,
    options: &MeshOptions,
    dec: &Decider,
) -> Result<(), Refusal> {
    let mut limits = BTreeMap::<FaceId, Rational>::new();
    for (&face, chart) in charts.iter() {
        let Surface::BSpline(SplineSupport::RollingSaddle(saddle)) = &chart.surface else {
            continue;
        };
        let law = saddle.definition().law();
        if law.ring != catallax_shapes::SaddleRing::Overlap || law.sides != [-1, -1] {
            continue;
        }
        // In an overlap inside both cylinders, the cylinder facets and the
        // rounded strip cut into the same small volume. Sample all three
        // surfaces at a chord tied to the roll radius, even in a coarse view.
        let goal = dec.enclose_at(&law.radius, chart::BITS)?.lo().mul_pow2(-3);
        if goal >= options.chord_tolerance || goal <= Rational::zero() {
            continue;
        }
        let rails = catallax_topology::saddle_rows(model, face)
            .ok_or_else(|| failure("overlap saddle has no checked rails"))?;
        let incident = rails.into_iter().flat_map(|(edge, _)| {
            model
                .coedges_of_edge(edge)
                .into_iter()
                .filter_map(|coedge| model.owner_of_coedge(coedge).map(|(_, face)| face))
        });
        for face in incident.chain(std::iter::once(face)) {
            let limit = limits.entry(face).or_insert_with(|| goal.clone());
            if goal < *limit {
                *limit = goal.clone();
            }
        }
    }
    for (face, limit) in limits {
        if let Some(chart) = charts.get_mut(&face) {
            chart.chord_goal = Some(limit);
        }
    }
    Ok(())
}

/// Builds preview data from shared charts, optionally with prepared junction rows.
pub(crate) fn build_preview(
    model: &Model,
    body: BodyId,
    options: &crate::PreviewOptions,
    junction: Option<crate::junction::Junction>,
    dec: &mut Decider,
) -> Result<crate::PreviewMesh, Refusal> {
    let visual = options;
    let options = MeshOptions {
        chord_tolerance: options.chord_tolerance.clone(),
        angular_deviation: if junction.is_some() {
            None
        } else {
            options.angular_deviation.clone()
        },
        max_vertices: options.max_vertices,
        max_edge_length: None,
        max_aspect_ratio: None,
    };
    if junction.is_some() {
        let (mesh, _) = build_junction(
            model,
            body,
            Plan {
                options: &options,
                level: FaceLevel::Preview,
                capture_lower: false,
                spans: crate::Spans::Whole,
            },
            junction,
            dec,
        )?;
        return Ok(crate::PreviewMesh::from_mesh(mesh));
    }
    let faces = model.faces_of_body(body);
    let mut charts = faces
        .iter()
        .map(|&face| Ok((face, regular_chart(model, face, &options, dec)?)))
        .collect::<Result<BTreeMap<_, _>, Refusal>>()?;
    let mut boundaries = crate::preview::edges::build(model, body, &charts, visual, dec)?;
    // Sides between points that faces share, each for the first face that has it.
    let shared = boundaries.mesh.positions.len();
    let chords = (boundaries.mesh.edges.iter()).flat_map(|edge| edge.vertices.windows(2));
    let mut prior_chords: BTreeSet<(usize, usize)> = chords
        .map(|ends| (ends[0].min(ends[1]), ends[0].max(ends[1])))
        .collect();
    let mut noted = 0;
    for face in faces {
        for triangle in &boundaries.mesh.triangles[noted..] {
            let [a, b, c] = triangle.vertices;
            let sides = [(a, b), (b, c), (c, a)].map(|(a, b)| (a.min(b), a.max(b)));
            prior_chords.extend(sides.into_iter().filter(|side| side.1 < shared));
        }
        noted = boundaries.mesh.triangles.len();
        crate::preview::strips::restrict(model, face, charts.get_mut(&face).unwrap(), &boundaries);
        if crate::preview::strips::build(model, face, &charts[&face], &mut boundaries, visual, dec)?
        {
            continue;
        }
        let chart = &charts[&face];
        let definition = model.face(face);
        let mut segments = Vec::new();
        let mut projected = Vec::new();
        for &boundary in &definition.loops {
            match model.loop_(boundary) {
                Loop::Vertex(vertex) => projected
                    .push(chart.project(boundaries.mesh.positions[boundaries.vertices[vertex]])),
                Loop::Coedges(coedges) => {
                    for &coedge in coedges {
                        let coedge = model.coedge(coedge);
                        let edge = &boundaries.mesh.edges[boundaries.edges[&coedge.edge]];
                        for pair in edge.vertices.windows(2) {
                            let [first, last] = if coedge.sense == Sense::Same {
                                [pair[0], pair[1]]
                            } else {
                                [pair[1], pair[0]]
                            };
                            if first == last && boundaries.merged_vertices {
                                continue;
                            }
                            let [a, b] = chart.chord(
                                boundaries.mesh.positions[first],
                                boundaries.mesh.positions[last],
                            );
                            segments.push((a, b, first, last));
                        }
                    }
                }
            }
        }
        if boundaries.merged_vertices {
            // Only simplified boundaries need cancellation. Preserve the usual
            // insertion order and avoid a second index for ordinary previews.
            let mut surviving = BTreeMap::new();
            for (a, b, first, last) in segments {
                // Include chart lifts: periodic arcs can share mesh endpoints
                // without tracing the same segment in the chart.
                if surviving.remove(&(last, first, key(b), key(a))).is_none() {
                    surviving.insert((first, last, key(a), key(b)), (a, b, first, last));
                }
            }
            segments = surviving.into_values().collect();
        }
        if boundaries.merged_vertices
            && segments.is_empty()
            && definition
                .loops
                .iter()
                .any(|&boundary| matches!(model.loop_(boundary), Loop::Coedges(_)))
        {
            let end = boundaries.mesh.triangles.len();
            boundaries.mesh.faces.push(crate::PreviewFace {
                face,
                triangles: end..end,
            });
            continue;
        }
        projected.extend(segments.iter().flat_map(|&(a, b, _, _)| [a, b]));
        let bounds = chart_bounds(chart, &segments, &projected);
        if bounds
            .iter()
            .any(|b| !b[0].is_finite() || !b[1].is_finite() || b[0] >= b[1])
        {
            return Err(failure("preview face has no finite parameter region"));
        }
        let hessian = chart.hessian(bounds[1][0].abs().max(bounds[1][1].abs()), dec)?;
        let rails = edges::Rails::default();
        let wishes = Wishes::default();
        let is_ruled = ruled(model, face, chart, &options);
        let mut positions = Positions::detached(std::mem::take(&mut boundaries.mesh.positions));
        let mut builder = FaceBuilder {
            chart,
            options: &options,
            band: None,
            collapsed_station: None,
            ruled: is_ruled,
            stretch: 1.0,
            unproved: true,
            positions: &mut positions,
            rails: &rails,
            wishes: &wishes,
            cdt: Cdt::new(),
            canonical: BTreeMap::new(),
            errors: Vec::new(),
            filtered_errors: Vec::new(),
            interior_left: BTreeSet::new(),
            collar_edges: BTreeSet::new(),
            protected_band: None,
            prior_chords: &prior_chords,
            bounds,
            filtered_hessian: hessian.each_ref().map(Interval::from_rational),
            hessian: hessian.into_owned(),
            seeds: None,
            dec,
        };
        builder.boundary(&segments, definition.sense)?;
        // Planar interpolation is affine. Grid seeds add no resolution, and a
        // rounded bounding-box corner can land just inside a shared chord.
        if !matches!(chart.surface, Surface::Plane(_)) {
            builder.grid()?;
        }
        let triangles = builder.finish_preview(face, definition.sense)?;
        boundaries.mesh.positions = positions.into_local();
        let start = boundaries.mesh.triangles.len();
        boundaries.mesh.triangles.extend(triangles);
        boundaries.mesh.faces.push(crate::PreviewFace {
            face,
            triangles: start..boundaries.mesh.triangles.len(),
        });
    }
    if boundaries.merged_vertices && model.body(body).kind == catallax_topology::BodyKind::Solid {
        check_boundary(&boundaries.mesh.triangles, &BTreeSet::new())?;
    }
    Ok(boundaries.mesh)
}
