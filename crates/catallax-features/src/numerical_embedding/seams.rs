//! A seam vertex on a rim arc, for a band whose rim leaves the usual seam
//! no room.
//!
//! [`rings::close_band`] ends a cylinder band's seam at the rim's first
//! vertex. Where the seam meets the rim before its end, at another vertex
//! or where the rim passes over it ([`rings::seam_meets_rim`]), admission
//! refuses the body. Such a body is
//! embedded from a scratch copy in which one rim arc is cut in two at a new
//! vertex and the rim starts there. The cut changes no surface and no curve.
//! A body whose seam is clear is embedded as it is.

use super::*;
use catallax_shapes::PointDef;
use catallax_topology::{Body, BodyKind, Coedge, Edge, Face, Lump, Shell, Vertex};

/// The least angle, in radians, between the new seam and any rim vertex.
const CLEAR: f64 = 1.0 / (1u64 << 20) as f64;

/// Where a band's rim is cut to give its seam a vertex of its own.
pub(super) struct Cut {
    face: FaceId,
    edge: EdgeId,
    point: [f64; 3],
}

#[cfg(test)]
impl Cut {
    /// The edge that is cut.
    pub(super) fn edge(&self) -> EdgeId {
        self.edge
    }

    pub(super) fn point(&self) -> [f64; 3] {
        self.point
    }
}

/// Prefer the selected ring's natural start, then an arc midpoint. If the
/// rim doubles back, only part of an arc may fit in the one-turn chart.
/// No edge that the operation needs whole can host a cut.
pub(super) fn plan(
    id: FaceId,
    face: &NumericalFace,
    rim: usize,
    edges: &[NumericalEdge],
    edge_ids: &[EdgeId],
    keep: &BTreeSet<EdgeId>,
    dec: &mut Decider,
) -> Result<Option<Cut>, Refusal> {
    let row = &face.loops[rim];
    let Some(ring) = face.loops[1 - rim].first() else {
        return Ok(None);
    };
    let u = |trim: &NumericalTrim, end: usize| trim.uv[end][0].to_f64_nearest();
    let mut arcs: Vec<_> = row
        .iter()
        .enumerate()
        .filter(|(_, trim)| {
            trim.edge < edge_ids.len()
                && !keep.contains(&edge_ids[trim.edge])
                && matches!(edges[trim.edge].curve, Curve::Circle(_))
        })
        .map(|(i, trim)| ((u(trim, 1) - u(trim, 0)).abs(), i))
        .collect();
    // A stable sort keeps the rim's order among equal turns.
    arcs.sort_by(|a, b| b.0.total_cmp(&a.0));
    let winding = u(row.last().expect("finite rim"), 1) - u(&row[0], 0);
    let start = if keep.contains(&edge_ids[ring.edge])
        && let Curve::Circle(circle) = &edges[ring.edge].curve
    {
        Some(Circle64::new(circle, dec)?.point(0.0))
    } else {
        None
    };
    let mut fallback = None;
    for (turn, index) in arcs {
        let trim = &row[index];
        dec.charge_work(1)?;
        if turn <= 2.0 * CLEAR {
            break;
        }
        let edge = &edges[trim.edge];
        let Curve::Circle(circle) = &edge.curve else {
            unreachable!("filtered above")
        };
        // With the cut as origin, every vertex must be in (0, one turn).
        // Preceding vertices move forward one turn when the rim rotates.
        let sign = winding.signum();
        let a = sign * u(trim, 0);
        let b = sign * u(trim, 1);
        let mut low = a.min(b) + CLEAR;
        let mut high = a.max(b) - CLEAR;
        for (i, other) in row.iter().enumerate() {
            let lifted = sign * (u(other, 0) + if i <= index { winding } else { 0.0 });
            low = low.max(lifted - winding.abs() + CLEAR);
            high = high.min(lifted - CLEAR);
        }
        if low >= high {
            continue;
        }
        let clear = |at: f64| {
            low <= at
                && at <= high
                && !rings::seam_meets(row, sign * at, [&ring.uv[0][1], &trim.uv[0][1]])
        };
        let [from, to] = edge.parameters.each_ref().map(Rational::to_f64_nearest);
        let middle = 0.5 * (a + b);
        let cut = |share: f64, dec: &mut Decider| -> Result<Cut, Refusal> {
            let share = if trim.sense == Sense::Same {
                share
            } else {
                1.0 - share
            };
            Ok(Cut {
                face: id,
                edge: edge_ids[trim.edge],
                point: Circle64::new(circle, dec)?.point(from + (to - from) * share),
            })
        };
        if let Some(start) = start {
            let frame = Circle64::new(circle, dec)?;
            let phase = frame.phase(start);
            let tau = std::f64::consts::TAU;
            let phase = phase + ((0.5 * (from + to) - phase) / tau).round() * tau;
            let share = (phase - from) / (to - from);
            let share = if trim.sense == Sense::Same {
                share
            } else {
                1.0 - share
            };
            if clear(a + (b - a) * share) {
                return cut(share, dec).map(Some);
            }
        }
        if clear(middle) {
            if start.is_none() {
                return cut(0.5, dec).map(Some);
            }
            if fallback.is_none() {
                fallback = Some(cut(0.5, dec)?);
            }
        } else if fallback.is_none() {
            let at = 0.5 * (low + high);
            if clear(at) {
                fallback = Some(cut((at - a) / (b - a), dec)?);
            }
        }
    }
    Ok(fallback)
}

/// The keys of what the cuts made or replaced, by the scratch model's
/// handles: a replaced face keeps the key of the body's face, and a cut
/// edge's parts and its new vertex are named after the body's edge.
#[derive(Default)]
pub(super) struct Names {
    faces: BTreeMap<FaceId, String>,
    edges: BTreeMap<EdgeId, String>,
    vertices: BTreeMap<VertexId, String>,
}

impl Names {
    /// Writes the keys into a definition embedded from the scratch body.
    pub(super) fn restore(
        &self,
        model: &Model,
        body: BodyId,
        definition: &mut NumericalDefinition,
        trims: &mut [NumericalNativeTrim],
    ) {
        if self.faces.is_empty() {
            return;
        }
        let mut faces = BTreeMap::new();
        let mut edges = BTreeMap::new();
        for (id, face) in model.faces_of_body(body).iter().zip(&mut definition.faces) {
            if let Some(key) = self.faces.get(id) {
                let scratch = std::mem::replace(&mut face.key, key.clone());
                edges.insert(
                    format!("{scratch}:periodic-seam"),
                    format!("{key}:periodic-seam"),
                );
                faces.insert(scratch, key.clone());
            }
        }
        let own = model.edges_of_body(body);
        for (index, edge) in definition.edges.iter_mut().enumerate() {
            let key = match own.get(index) {
                Some(id) => self.edges.get(id),
                // A band's seam is named after its face.
                None => edges.get(&edge.key),
            };
            if let Some(key) = key {
                let scratch = std::mem::replace(&mut edge.key, key.clone());
                edges.insert(scratch, key.clone());
            }
        }
        for (id, vertex) in model
            .vertices_of_body(body)
            .iter()
            .zip(&mut definition.vertices)
        {
            if let Some(key) = self.vertices.get(id) {
                vertex.key.clone_from(key);
            }
        }
        for trim in trims {
            if let Some(key) = faces.get(&trim.face) {
                trim.face.clone_from(key);
            }
            if let Some(key) = edges.get(&trim.edge) {
                trim.edge.clone_from(key);
            }
        }
    }
}

/// A copy of the model with `body` built again beside it: the cut's edge in
/// two parts that meet at a new vertex, and the band's rim started there.
/// Every face that does not use the edge is the body's own.
pub(super) fn cut(
    model: &Model,
    body: BodyId,
    cut: &Cut,
    names: &mut Names,
) -> Result<(Model, BodyId), Refusal> {
    let [lump] = model.body(body).lumps[..] else {
        return Err(unsupported("a seam cut needs one closed shell"));
    };
    let [shell] = model.lump(lump).shells[..] else {
        return Err(unsupported("a seam cut needs one closed shell"));
    };
    let mut scratch = model.clone();
    let [x, y, z] = [
        exact(cut.point[0])?,
        exact(cut.point[1])?,
        exact(cut.point[2])?,
    ];
    let point = scratch.geom_mut().add_point(PointDef::Explicit(Point3::new(
        x.into(),
        y.into(),
        z.into(),
    )));
    let vertex = scratch.add_vertex(Vertex {
        point,
        tolerance: None,
    });
    // In the edge's own direction: its start to the vertex, the vertex to
    // its end.
    let whole = model.edge(cut.edge).clone();
    let parts = [
        scratch.add_edge(Edge {
            end: Some(vertex),
            ..whole.clone()
        }),
        scratch.add_edge(Edge {
            start: Some(vertex),
            ..whole
        }),
    ];
    let base = names
        .edges
        .get(&cut.edge)
        .cloned()
        .unwrap_or_else(|| format!("{:?}", cut.edge));
    for (part, edge) in parts.iter().enumerate() {
        names
            .edges
            .insert(*edge, format!("{base}:seam-part/{part}"));
    }
    names.vertices.insert(vertex, format!("{base}:seam-vertex"));
    let mut faces = model.shell(shell).faces.clone();
    for slot in &mut faces {
        let face = model.face(*slot).clone();
        let mut changed = false;
        let mut loops = Vec::with_capacity(face.loops.len());
        for boundary in &face.loops {
            let uses = match model.loop_(*boundary) {
                Loop::Coedges(uses)
                    if uses.iter().any(|use_| model.coedge(*use_).edge == cut.edge) =>
                {
                    uses
                }
                _ => {
                    loops.push(*boundary);
                    continue;
                }
            };
            changed = true;
            let mut row = Vec::with_capacity(uses.len() + 1);
            let mut leaves = 0;
            for use_ in uses {
                let use_ = model.coedge(*use_);
                if use_.edge != cut.edge {
                    row.push(scratch.add_coedge(use_.clone()));
                    continue;
                }
                let halves = match use_.sense {
                    Sense::Same => parts,
                    Sense::Reversed => [parts[1], parts[0]],
                };
                row.push(scratch.add_coedge(Coedge {
                    edge: halves[0],
                    sense: use_.sense,
                }));
                // The second half leaves the new vertex.
                leaves = row.len();
                row.push(scratch.add_coedge(Coedge {
                    edge: halves[1],
                    sense: use_.sense,
                }));
            }
            if *slot == cut.face {
                row.rotate_left(leaves);
            }
            loops.push(scratch.add_loop(Loop::Coedges(row)));
        }
        if changed {
            let key = names
                .faces
                .get(slot)
                .cloned()
                .unwrap_or_else(|| format!("{slot:?}"));
            *slot = scratch.add_face(Face { loops, ..face });
            names.faces.insert(*slot, key);
        }
    }
    let shell = scratch.add_shell(Shell { faces });
    let lump = scratch.add_lump(Lump {
        shells: vec![shell],
    });
    let body = scratch.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: Default::default(),
    });
    Ok((scratch, body))
}
