//! Shared, unproved edge polylines. Sampling never constructs chord certificates.
use std::collections::{BTreeMap, BTreeSet};

use catallax_intersect::{TracePiece, trace};
use catallax_numbers::{Ball, Decider, Interval, Rational, Refusal};
use catallax_topology::{BodyId, EdgeId, FaceId, Model, Sense, VertexId};

use crate::{
    PreviewEdge, PreviewMesh, PreviewOptions,
    chart::{self, Chart, align},
    failure,
};

pub(crate) struct Boundaries {
    pub(crate) mesh: PreviewMesh,
    pub(crate) edges: BTreeMap<EdgeId, usize>,
    pub(crate) vertices: BTreeMap<VertexId, usize>,
    pub(crate) merged_vertices: bool,
}

// Preview-only simplification, one million times smaller than 1 nm in mm.
// This does not change retained positions, predicates, or certified sampling.
const VERTEX_MERGE_MM: f64 = 1e-12;

impl Boundaries {
    fn split_merged_chords(
        &mut self,
        options: &PreviewOptions,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let count = self.vertices.len() as u64;
        // Bill deduplication and three sorted indices before allocating them.
        let index_work = count
            .saturating_mul(u64::from(count.max(1).ilog2()) + 1)
            .saturating_mul(4);
        dec.charge_work(index_work)?;
        let tolerance = VERTEX_MERGE_MM.min(options.chord_tolerance.to_f64_nearest() * 0.25);
        let vertices: BTreeSet<_> = self.vertices.values().copied().collect();
        let sorted: [Vec<_>; 3] = std::array::from_fn(|axis| {
            let mut indices: Vec<_> = vertices.iter().copied().collect();
            indices.sort_by(|&a, &b| {
                self.mesh.positions[a][axis].total_cmp(&self.mesh.positions[b][axis])
            });
            indices
        });
        // Welding can put a vertex inside another edge's chord. Split the shared
        // polyline here so both incident faces cancel the same oriented segments.
        // Each visit adds at most one reference, so this also caps added storage.
        let mut visits_left = options.max_vertices;
        for edge in &mut self.mesh.edges {
            let mut split = vec![edge.vertices[0]];
            for pair in edge.vertices.windows(2) {
                dec.check_deadline()?;
                let [a, b] = [pair[0], pair[1]].map(|index| self.mesh.positions[index]);
                let delta: [f64; 3] = std::array::from_fn(|i| b[i] - a[i]);
                let axis = (0..3)
                    .max_by(|&i, &j| delta[i].abs().total_cmp(&delta[j].abs()))
                    .unwrap();
                if delta[axis] != 0.0 {
                    let lo = a[axis].min(b[axis]);
                    let hi = a[axis].max(b[axis]);
                    let candidates = &sorted[axis];
                    let first = candidates.partition_point(|&i| self.mesh.positions[i][axis] <= lo);
                    let last = candidates.partition_point(|&i| self.mesh.positions[i][axis] < hi);
                    let mut interior = Vec::new();
                    for &index in &candidates[first..last] {
                        visits_left = visits_left.checked_sub(1).ok_or_else(|| {
                            failure("preview boundary repair reached max_vertices visits")
                        })?;
                        dec.charge_work(1)?;
                        let p = self.mesh.positions[index];
                        let t = (p[axis] - a[axis]) / delta[axis];
                        let d: [f64; 3] = std::array::from_fn(|i| p[i] - (a[i] + t * delta[i]));
                        if d[0].hypot(d[1]).hypot(d[2]) <= tolerance {
                            interior.push(index);
                        }
                    }
                    if delta[axis] < 0.0 {
                        interior.reverse();
                    }
                    split.extend(interior);
                }
                split.push(pair[1]);
            }
            edge.vertices = split;
        }
        Ok(())
    }

    fn push(&mut self, point: [f64; 3], options: &PreviewOptions) -> Result<usize, Refusal> {
        if self.mesh.positions.len() >= options.max_vertices {
            return Err(failure("preview boundary reached max_vertices"));
        }
        let index = self.mesh.positions.len();
        self.mesh.positions.push(point);
        Ok(index)
    }
    fn vertex(
        &mut self,
        model: &Model,
        vertex: VertexId,
        nearby: &mut BTreeMap<[i64; 3], Vec<usize>>,
        options: &PreviewOptions,
        dec: &Decider,
    ) -> Result<usize, Refusal> {
        if let Some(&index) = self.vertices.get(&vertex) {
            return Ok(index);
        }
        let tolerance = VERTEX_MERGE_MM.min(options.chord_tolerance.to_f64_nearest() * 0.25);
        let p = model.geom().position(model.vertex(vertex).point);
        let point = chart::position(&[
            dec.enclose_at(&p.x, chart::BITS)?,
            dec.enclose_at(&p.y, chart::BITS)?,
            dec.enclose_at(&p.z, chart::BITS)?,
        ])?;
        let cell = point.map(|x| libm::floor(x / VERTEX_MERGE_MM) as i64);
        let mut existing = None;
        for x in -1..=1 {
            for y in -1..=1 {
                for z in -1..=1 {
                    let key = [
                        cell[0].saturating_add(x),
                        cell[1].saturating_add(y),
                        cell[2].saturating_add(z),
                    ];
                    for &index in nearby.get(&key).into_iter().flatten() {
                        let other = self.mesh.positions[index];
                        let d: [f64; 3] = std::array::from_fn(|i| point[i] - other[i]);
                        if d[0].hypot(d[1]).hypot(d[2]) <= tolerance {
                            existing = Some(existing.map_or(index, |old: usize| old.min(index)));
                        }
                    }
                }
            }
        }
        let index = if let Some(index) = existing {
            self.merged_vertices = true;
            index
        } else {
            let index = self.push(point, options)?;
            nearby.entry(cell).or_default().push(index);
            index
        };
        self.vertices.insert(vertex, index);
        Ok(index)
    }
}

fn sample(piece: &TracePiece, t: f64, dec: &Decider) -> Result<[f64; 3], Refusal> {
    if let Some(jets) = piece.taylor_interval(Interval::point(t).unwrap(), 0, dec)? {
        let values = jets[0].map(|x| x.mid());
        if values.iter().all(|x| x.is_finite()) {
            return Ok(values);
        }
    }
    chart::position(&piece.display_evaluate(&Ball::from_rational(&chart::q(t), chart::BITS), dec)?)
}

/// A piece of an edge halved this often is one of many, and not a whole small
/// ring.
const SHORT: u32 = 8;
/// The share of the chord below which a piece goes nowhere.
const NO_WAY: f64 = 1.0 / 1024.0;

struct Sampler<'a> {
    piece: &'a TracePiece,
    charts: &'a [&'a Chart],
    options: &'a PreviewOptions,
    chord: f64,
    turn: f64,
    dec: &'a Decider,
    boundaries: &'a mut Boundaries,
    indices: &'a mut Vec<usize>,
}

impl Sampler<'_> {
    fn segment(
        &mut self,
        interval: [f64; 2],
        ends: [usize; 2],
        middle: Option<[f64; 3]>,
        depth: u32,
    ) -> Result<(), Refusal> {
        self.dec.check_deadline()?;
        let [lo, hi] = interval;
        let [first, last] = ends;
        let a = self.boundaries.mesh.positions[first];
        let b = self.boundaries.mesh.positions[last];
        let mid = (lo + hi) * 0.5;
        let points = [
            sample(self.piece, lo + (hi - lo) * 0.25, self.dec)?,
            middle.map_or_else(|| sample(self.piece, mid, self.dec), Ok)?,
            sample(self.piece, lo + (hi - lo) * 0.75, self.dec)?,
        ];
        let mut small = points.iter().enumerate().all(|(i, p)| {
            let t = (i + 1) as f64 * 0.25;
            (0..3)
                .map(|k| (p[k] - (a[k] + (b[k] - a[k]) * t)).powi(2))
                .sum::<f64>()
                .sqrt()
                <= self.chord * 0.25
        });
        // Beside the tip of a cone an edge turns about the axis without going
        // anywhere. How far says nothing about a piece this much shorter than a
        // chord may be off.
        let far = |p: [f64; 3]| (0..3).map(|k| (p[k] - a[k]).powi(2)).sum::<f64>().sqrt();
        let still = depth >= SHORT && far(b).max(far(points[1])) <= self.chord * NO_WAY;
        for chart in self.charts {
            if !small {
                break;
            }
            if matches!(chart.surface, catallax_shapes::Surface::Plane(_)) {
                continue;
            }
            let [uv_a, uv_b] = chart.chord(a, b);
            let uv_m = align(chart.project(points[1]), uv_a, chart.periodic);
            // A corner sector needs the certified sampler's resolution in both
            // chart directions; a single direction leaves slivers along its arcs.
            if chart.great_circle_sector
                && let Some(angle) = &self.options.angular_deviation
            {
                small &= chart.edge_chord_within(
                    &[uv_a, uv_b, uv_m],
                    &self.options.chord_tolerance.mul_pow2(-3),
                    self.dec,
                )?;
                let span = (chart::q(uv_b[0]) - chart::q(uv_a[0])).abs()
                    + (chart::q(uv_b[1]) - chart::q(uv_a[1])).abs();
                small &= span * Rational::from_i64(16) <= *angle;
            }
            let limit = if still { f64::INFINITY } else { self.turn };
            for i in 0..2 {
                let angular = chart.periodic[i]
                    || (i == 1 && matches!(chart.surface, catallax_shapes::Surface::Sphere(_)));
                if angular {
                    small &= (uv_b[i] - uv_a[i]).abs() <= limit;
                    small &= (uv_m[i] - (uv_a[i] + uv_b[i]) * 0.5).abs() <= limit * 0.25;
                }
            }
            if small && matches!(chart.surface, catallax_shapes::Surface::Sphere(_)) {
                // Near a pole the straight UV segment can bow away from
                // the edge polyline. Split here, on both incident faces.
                let uv = std::array::from_fn(|i| uv_a[i].midpoint(uv_b[i]));
                let point = chart.preview_position(chart.canonical(uv), self.dec)?;
                let error = (0..3)
                    .map(|i| (point[i] - a[i].midpoint(b[i])).powi(2))
                    .sum::<f64>()
                    .sqrt();
                small &= error <= self.chord * 0.5;
            }
        }
        if small {
            self.indices.push(last);
            return Ok(());
        }
        if depth >= 32 {
            return Err(failure(
                "preview edge sampling did not resolve visual targets",
            ));
        }
        let middle = self.boundaries.push(points[1], self.options)?;
        self.segment([lo, mid], [first, middle], Some(points[0]), depth + 1)?;
        self.segment([mid, hi], [middle, last], Some(points[2]), depth + 1)
    }
}

pub(crate) fn build(
    model: &Model,
    body: BodyId,
    charts: &BTreeMap<FaceId, Chart>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Boundaries, Refusal> {
    let mut result = Boundaries {
        mesh: PreviewMesh::default(),
        edges: BTreeMap::new(),
        vertices: BTreeMap::new(),
        merged_vertices: false,
    };
    let mut nearby = BTreeMap::new();
    for vertex in model.vertices_of_body(body) {
        result.vertex(model, vertex, &mut nearby, options, dec)?;
    }
    let mut adjacent = BTreeMap::<EdgeId, Vec<&Chart>>::new();
    for (&face, chart) in charts {
        for &boundary in &model.face(face).loops {
            if let catallax_topology::Loop::Coedges(coedges) = model.loop_(boundary) {
                for &coedge in coedges {
                    adjacent
                        .entry(model.coedge(coedge).edge)
                        .or_default()
                        .push(chart);
                }
            }
        }
    }
    let chord = options.chord_tolerance.to_f64_nearest();
    let turn = options.angular_deviation.as_ref().map_or(0.125, |angle| {
        (angle.to_f64_nearest() / std::f64::consts::TAU * 0.5).min(0.125)
    });
    for edge_id in model.edges_of_body(body) {
        let edge = model.edge(edge_id);
        let (from, to) = if edge.sense == Sense::Same {
            (edge.start, edge.end)
        } else {
            (edge.end, edge.start)
        };
        let traced = trace(
            model.geom(),
            edge.curve,
            from.map(|v| model.vertex(v).point),
            to.map(|v| model.vertex(v).point),
            dec,
        )?;
        let pieces = traced.value.pieces();
        let piece = pieces
            .first()
            .ok_or_else(|| failure("preview edge has no finite trace"))?;
        let first = if let Some(vertex) = from {
            result.vertices[&vertex]
        } else {
            result.push(sample(piece, 0.0, dec)?, options)?
        };
        let end = to.map_or(first, |vertex| result.vertices[&vertex]);
        let mut indices = vec![first];
        for (i, piece) in pieces.iter().enumerate() {
            let last = if i + 1 == pieces.len() {
                end
            } else {
                // An edge that starts or ends by rounding beside a joint of its
                // trace has a piece there with no length to draw.
                let joint = sample(piece, 1.0, dec)?;
                let from = result.mesh.positions[*indices.last().unwrap()];
                let short = |other: [f64; 3]| {
                    let d: [f64; 3] = std::array::from_fn(|i| joint[i] - other[i]);
                    d[0].hypot(d[1]).hypot(d[2]) <= VERTEX_MERGE_MM.min(chord * 0.25)
                };
                if short(from) {
                    continue;
                }
                if i + 2 == pieces.len() && short(result.mesh.positions[end]) {
                    end
                } else {
                    result.push(joint, options)?
                }
            };
            if i > 0 && last == end && *indices.last().unwrap() == end {
                break;
            }
            let start = *indices.last().unwrap();
            Sampler {
                piece,
                charts: &adjacent[&edge_id],
                options,
                chord,
                turn,
                dec,
                boundaries: &mut result,
                indices: &mut indices,
            }
            .segment([0.0, 1.0], [start, last], None, 0)?;
        }
        if edge.sense == Sense::Reversed {
            indices.reverse();
        }
        result.edges.insert(edge_id, result.mesh.edges.len());
        result.mesh.edges.push(PreviewEdge {
            edge: edge_id,
            vertices: indices,
        });
    }
    if result.merged_vertices {
        result.split_merged_chords(options, dec)?;
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::with_operation_budget;
    use catallax_shapes::{Curve, Line, Point3, PointDef, Vector3};
    use catallax_topology::{Edge, Vertex};

    fn crowded_chords(count: usize, edges: usize, on_chord: bool) -> Boundaries {
        let mut model = Model::new();
        let positions: Vec<_> = [[0.0; 3], [(count + 1) as f64, 0.0, 0.0]]
            .into_iter()
            .chain((1..=count).map(|i| [i as f64, f64::from(!on_chord), 0.0]))
            .collect();
        let vertices = positions
            .iter()
            .enumerate()
            .map(|(index, p)| {
                let [x, y, z] = p.map(|x| chart::q(x).into());
                let point = model
                    .geom_mut()
                    .add_point(PointDef::Explicit(Point3::new(x, y, z)));
                (
                    model.add_vertex(Vertex {
                        point,
                        tolerance: None,
                    }),
                    index,
                )
            })
            .collect::<BTreeMap<_, _>>();
        let curve = model.geom_mut().add_curve(Curve::Line(Line {
            origin: Point3::origin(),
            dir: Vector3::new(1.into(), 0.into(), 0.into()),
        }));
        let ends: Vec<_> = vertices.keys().copied().take(2).collect();
        let edges = (0..edges)
            .map(|_| PreviewEdge {
                edge: model.add_edge(Edge {
                    curve,
                    sense: Sense::Same,
                    start: Some(ends[0]),
                    end: Some(ends[1]),
                    tolerance: None,
                }),
                vertices: vec![0, 1],
            })
            .collect();
        Boundaries {
            mesh: PreviewMesh {
                positions,
                edges,
                ..PreviewMesh::default()
            },
            vertices,
            edges: BTreeMap::new(),
            merged_vertices: true,
        }
    }

    #[test]
    fn merged_chord_search_is_bounded_without_an_operation_allowance() {
        let mut boundaries = crowded_chords(4096, 4096, false);
        let options = PreviewOptions {
            max_vertices: boundaries.mesh.positions.len(),
            ..PreviewOptions::default()
        };
        let result = boundaries.split_merged_chords(&options, &mut Decider::default());
        assert_eq!(result.unwrap_err().code, "mesh.precision-or-budget");
    }

    #[test]
    fn merged_chord_splits_have_bounded_reference_growth() {
        let mut boundaries = crowded_chords(16, 16, true);
        let original: usize = boundaries
            .mesh
            .edges
            .iter()
            .map(|edge| edge.vertices.len())
            .sum();
        let options = PreviewOptions {
            max_vertices: boundaries.mesh.positions.len(),
            ..PreviewOptions::default()
        };
        let result = boundaries.split_merged_chords(&options, &mut Decider::default());
        assert_eq!(result.unwrap_err().code, "mesh.precision-or-budget");
        let references: usize = boundaries
            .mesh
            .edges
            .iter()
            .map(|edge| edge.vertices.len())
            .sum();
        assert!(references <= original + options.max_vertices);
    }

    #[test]
    fn merged_chord_search_honors_the_existing_operation_allowance() {
        let mut boundaries = crowded_chords(4096, 4096, false);
        let (result, work) = with_operation_budget(8, || {
            boundaries.split_merged_chords(&PreviewOptions::default(), &mut Decider::default())
        });
        assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
        assert!(work.used <= 8);
        assert!(work.exhausted);
    }

    #[test]
    fn merged_chord_split_replays_at_its_measured_work_limit() {
        let options = PreviewOptions {
            max_vertices: 4,
            ..PreviewOptions::default()
        };
        let run = || {
            let mut boundaries = crowded_chords(2, 1, true);
            let mut dec = Decider::default();
            boundaries.split_merged_chords(&options, &mut dec)?;
            assert!(dec.stats().work > 0);
            Ok::<_, Refusal>(boundaries.mesh.edges[0].vertices.clone())
        };
        let (result, work) = with_operation_budget(1000, run);
        assert_eq!(result.unwrap(), [0, 2, 3, 1]);
        assert!(!work.exhausted);
        let (exact, exact_work) = with_operation_budget(work.used, run);
        assert_eq!(exact.unwrap(), [0, 2, 3, 1]);
        assert_eq!(exact_work.used, work.used);
        assert!(!exact_work.exhausted);
        let (short, short_work) = with_operation_budget(work.used - 1, run);
        assert_eq!(short.unwrap_err().code, "numbers.operation-budget");
        assert!(short_work.exhausted);
    }
}
