//! What meets what in a body: which faces hold each edge and each vertex.
//!
//! A body's lumps, shells, faces, loops and coedges are all in place when the
//! body is added and none of them changes afterwards, so each body is read
//! once, on the first question that needs it, and every later one is a lookup.
//! A search of all faces for each entity grows with the square of the body,
//! and a mesh part has a face for almost every triangle.
//!
//! The table holds incidence only. Face origins and edge construction names
//! can still change, so names are read from the model at each question.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex, PoisonError};

use crate::{BodyId, EdgeId, FaceId, Loop, Model, VertexId};

/// The faces of one body, and those that meet at each of its edges and vertices.
#[derive(Debug, Default)]
pub struct BodyIncidence {
    faces: BTreeSet<FaceId>,
    edges: BTreeMap<EdgeId, Vec<FaceId>>,
    vertices: BTreeMap<VertexId, Vec<FaceId>>,
}

/// Lists `face` once among the faces at `key`. The faces come one after
/// another, so only the last one listed can be this one already.
fn meet<K: Ord>(at: &mut BTreeMap<K, Vec<FaceId>>, key: K, face: FaceId) {
    let faces = at.entry(key).or_default();
    if faces.last() != Some(&face) {
        faces.push(face);
    }
}

impl BodyIncidence {
    fn read(model: &Model, body: BodyId) -> Self {
        let mut read = Self::default();
        for face in model.unique_faces(body) {
            read.faces.insert(face);
            for lp in &model.face(face).loops {
                match model.loop_(*lp) {
                    Loop::Vertex(vertex) => meet(&mut read.vertices, *vertex, face),
                    Loop::Coedges(coedges) => {
                        for coedge in coedges {
                            let id = model.coedge(*coedge).edge;
                            meet(&mut read.edges, id, face);
                            let edge = model.edge(id);
                            for vertex in [edge.start, edge.end].into_iter().flatten() {
                                meet(&mut read.vertices, vertex, face);
                            }
                        }
                    }
                }
            }
        }
        for wire in &model.body(body).wires {
            for coedge in &wire.coedges {
                let id = model.coedge(*coedge).edge;
                read.edges.entry(id).or_default();
                let edge = model.edge(id);
                for vertex in [edge.start, edge.end].into_iter().flatten() {
                    read.vertices.entry(vertex).or_default();
                }
            }
        }
        read
    }

    /// Whether the body has this face.
    pub fn has_face(&self, face: FaceId) -> bool {
        self.faces.contains(&face)
    }

    /// The faces with this edge in a loop, each once, in the body's face order.
    /// Empty for a wire edge; `None` for an edge the body does not have.
    pub fn faces_at_edge(&self, edge: EdgeId) -> Option<&[FaceId]> {
        self.edges.get(&edge).map(Vec::as_slice)
    }

    /// The faces that meet at this vertex, each once, in the body's face order.
    /// Empty for a wire vertex; `None` for a vertex the body does not have.
    pub fn faces_at_vertex(&self, vertex: VertexId) -> Option<&[FaceId]> {
        self.vertices.get(&vertex).map(Vec::as_slice)
    }
}

/// The tables read so far. A copy of the model keeps its own: two copies can
/// each add a different body under the same handle.
#[derive(Debug, Default)]
pub(super) struct Incidences(Mutex<BTreeMap<BodyId, Arc<BodyIncidence>>>);

impl Clone for Incidences {
    fn clone(&self) -> Self {
        let read = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        Self(Mutex::new(read.clone()))
    }
}

impl Model {
    /// The faces of a body and what meets at its edges and vertices. Read on
    /// the first question about the body and shared by every later one.
    pub fn incidence(&self, body: BodyId) -> Arc<BodyIncidence> {
        let mut read = self
            .incidence
            .0
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        read.entry(body)
            .or_insert_with(|| Arc::new(BodyIncidence::read(self, body)))
            .clone()
    }
}
