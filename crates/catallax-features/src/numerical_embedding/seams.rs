//! A seam vertex on a rim arc, for a band whose rim leaves the usual seam
//! no room.
//!
//! [`rings::close_band`] ends a cylinder band's seam at the rim's first
//! vertex. Where another rim vertex lies on the seam before its end
//! ([`rings::seam_meets_rim`]), admission refuses the body. Such a body is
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
}

/// Whether some band of `body` has the shape [`rings::seam_meets_rim`] looks
/// at: a cylinder between one closed circle and a rim of several edges. No
/// other body is ever cut, and this asks nothing of the decider.
pub(super) fn possible(model: &Model, body: BodyId) -> bool {
    let closed = |uses: &[catallax_topology::CoedgeId]| {
        let [only] = uses else {
            return false;
        };
        let edge = model.edge(model.coedge(*only).edge);
        edge.start == edge.end && matches!(model.geom().curve(edge.curve), Curve::Circle(_))
    };
    model.faces_of_body(body).into_iter().any(|id| {
        let face = model.face(id);
        let [first, second] = face.loops[..] else {
            return false;
        };
        let (Loop::Coedges(first), Loop::Coedges(second)) =
            (model.loop_(first), model.loop_(second))
        else {
            return false;
        };
        matches!(model.geom().surface(face.surface), Surface::Cylinder(_))
            && (closed(first) && second.len() > 1 || closed(second) && first.len() > 1)
    })
}

/// The cut for the band `face`, whose rim is its loop `rim`: the middle of
/// the rim arc that turns furthest round the axis, among the arcs whose
/// middle meridian meets no rim vertex. Arcs that turn equally far are taken
/// in the rim's order.
///
/// No edge of `keep` is cut: an operation that builds on an edge of the body
/// finds it whole in the embedding. Where the band's ring is one of them, the
/// operation works along that ring from where the ring's own curve starts,
/// and the ring's vertex stands where the seam ends. So the seam ends under
/// that start where a rim arc passes clear below it, and at the middle of the
/// longest clear arc otherwise.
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
    let u = |trim: &NumericalTrim, end: usize| trim.uv[end][0].to_f64_nearest();
    let clear = |meridian: f64| {
        row.iter()
            .all(|other| (0..2).all(|end| rings::turn_gap(u(other, end) - meridian) >= CLEAR))
    };
    let cuttable: Vec<_> = row
        .iter()
        .filter(|trim| {
            trim.edge < edge_ids.len()
                && !keep.contains(&edge_ids[trim.edge])
                && matches!(edges[trim.edge].curve, Curve::Circle(_))
        })
        .collect();
    if let Some(ring) = face.loops[1 - rim].first()
        && ring.edge < edge_ids.len()
        && keep.contains(&edge_ids[ring.edge])
        && let Curve::Circle(circle) = &edges[ring.edge].curve
    {
        let own = Circle64::new(circle, dec)?;
        let radial = sub(own.point(0.0), own.center);
        for trim in &cuttable {
            dec.charge_work(1)?;
            let edge = &edges[trim.edge];
            let Curve::Circle(arc) = &edge.curve else {
                unreachable!("filtered above")
            };
            let arc = Circle64::new(arc, dec)?;
            // The arc's parameter on the ring start's meridian, taken into
            // the turn that starts at the arc's lower end.
            let [from, to] = edge.parameters.each_ref().map(Rational::to_f64_nearest);
            let turn = std::f64::consts::TAU;
            let at = libm::atan2(dot(radial, arc.y), dot(radial, arc.x));
            let at = at + ((from.min(to) - at) / turn).ceil() * turn;
            let share = (at - from) / (to - from);
            if !(share > 0.0 && share < 1.0) {
                continue;
            }
            let (first, last) = match trim.sense {
                Sense::Same => (u(trim, 0), u(trim, 1)),
                Sense::Reversed => (u(trim, 1), u(trim, 0)),
            };
            if clear(first + (last - first) * share) {
                return Ok(Some(Cut {
                    face: id,
                    edge: edge_ids[trim.edge],
                    point: arc.point(at),
                }));
            }
        }
    }
    let mut arcs: Vec<_> = cuttable
        .into_iter()
        .map(|trim| ((u(trim, 1) - u(trim, 0)).abs(), trim))
        .collect();
    // A stable sort keeps the rim's order among equal turns.
    arcs.sort_by(|a, b| b.0.total_cmp(&a.0));
    for (turn, trim) in arcs {
        dec.charge_work(1)?;
        if turn <= 4.0 * CLEAR {
            break;
        }
        if !clear(0.5 * (u(trim, 0) + u(trim, 1))) {
            continue;
        }
        let edge = &edges[trim.edge];
        let Curve::Circle(circle) = &edge.curve else {
            unreachable!("filtered above")
        };
        let at = (&edge.parameters[0] + &edge.parameters[1])
            .mul_pow2(-1)
            .to_f64_nearest();
        return Ok(Some(Cut {
            face: id,
            edge: edge_ids[trim.edge],
            point: Circle64::new(circle, dec)?.point(at),
        }));
    }
    Ok(None)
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
