//! The body that an edit works on.
//!
//! Its corners, edges and faces are read as lists and changed through this type only.

use crate::geom::V;
use crate::solid::{Edge, Face, Name, Vertex};

/// A solid of one or more separate shells.
#[derive(Clone, Debug, Default)]
pub struct Solid {
    vertices: Vec<Vertex>,
    edges: Vec<Edge>,
    faces: Vec<Face>,
    /// Where the boundary touches itself without sharing an edge, so that the
    /// body, or the gap between two lumps, has no thickness there: one point
    /// for each contact of two faces.
    pub touches: Vec<V>,
    /// Why it is not sure which side of a face is material, where it is not: a file whose
    /// marks do not agree and whose faces could bound more than one solid.
    pub unsure: Option<String>,
    /// The faces are a sheet and bound no solid, whether or not they close. A sheet is
    /// only ever read and written: no edit takes one.
    pub sheet: bool,
    /// What its file calls it.
    pub name: Name,
}

impl Solid {
    /// A body of these lists. A face names its edges by their places, and an edge its ends.
    pub fn of(vertices: Vec<Vertex>, edges: Vec<Edge>, faces: Vec<Face>) -> Self {
        Self {
            vertices,
            edges,
            faces,
            ..Self::default()
        }
    }

    /// The corners of the solid.
    pub fn vertices(&self) -> &[Vertex] {
        &self.vertices
    }

    /// The edges of the solid.
    pub fn edges(&self) -> &[Edge] {
        &self.edges
    }

    /// The faces of the solid.
    pub fn faces(&self) -> &[Face] {
        &self.faces
    }

    /// The three lists, to change one by what another says.
    pub fn lists_mut(&mut self) -> (&mut Vec<Vertex>, &mut Vec<Edge>, &mut Vec<Face>) {
        (&mut self.vertices, &mut self.edges, &mut self.faces)
    }

    /// The corners, to be changed.
    pub fn vertices_mut(&mut self) -> &mut Vec<Vertex> {
        &mut self.vertices
    }

    /// The edges, to be changed.
    pub fn edges_mut(&mut self) -> &mut Vec<Edge> {
        &mut self.edges
    }

    /// The faces, to be changed.
    pub fn faces_mut(&mut self) -> &mut Vec<Face> {
        &mut self.faces
    }
}
