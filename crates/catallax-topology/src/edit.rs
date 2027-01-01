//! Making a body of a model and changing one.
//!
//! A model only grows, and its bodies share vertices, edges and faces. [`BodyEdit`]
//! holds the handles of one body by place. A change adds an entity to the model and
//! puts its handle in the place of the old one, so no other body changes. At the
//! end [`BodyEdit::finish`] adds the body, with new boundaries for the faces whose
//! edges were changed.

use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_numbers::{Ball, Decider, MarkLog, Rational, Refusal};
use catallax_recipe::Origin;
use catallax_shapes::{BSplineCurve, Curve, Point3, PointDef, Surface};

use crate::numerical::CopyTag;
use crate::{
    Body, BodyId, BodyKind, Coedge, CoedgeId, Edge, EdgeId, Face, FaceId, Loop, Lump, Model, Sense,
    Shell, Trace, TracePath, Vertex, VertexId,
};

/// The two places in the parameters of a face where a use of an edge starts and ends,
/// the way its boundary runs.
pub type UseEnds = [[Rational; 2]; 2];

/// An edge's copy on a face.
#[derive(Clone, Debug)]
pub enum UseCopy {
    /// The foot of the edge itself, on a plane.
    Foot,
    /// Straight and at an even pace from one place to the other.
    Straight(UseEnds),
    /// The first two coordinates of a curve at the edge's own parameter.
    Curve(BSplineCurve),
}

/// One use of an edge in a boundary that is given to [`BodyEdit`].
#[derive(Clone, Debug)]
pub struct EdgeUse {
    /// The edge, by its place in the edit.
    pub edge: usize,
    /// The way the boundary runs along the edge.
    pub sense: Sense,
    /// The edge's copy on the face.
    pub copy: UseCopy,
    /// Which of the two copies was made from the other.
    pub tag: CopyTag,
}

impl EdgeUse {
    /// A use whose copy is not said to be made from the edge.
    pub fn new(edge: usize, sense: Sense, copy: UseCopy) -> Self {
        Self {
            edge,
            sense,
            copy,
            tag: CopyTag::Independent,
        }
    }
}

/// The faces of each shell of each lump, by their places in an edit.
pub type Shells = Vec<Vec<Vec<usize>>>;

/// A body of a model while it is made or changed.
#[derive(Clone, Debug)]
pub struct BodyEdit {
    model: Model,
    vertices: Vec<VertexId>,
    edges: Vec<EdgeId>,
    faces: Vec<FaceId>,
    // Every handle that has stood in a place: coedges and edges of the model go on
    // naming the one they were added with.
    vertex_at: BTreeMap<VertexId, usize>,
    edge_at: BTreeMap<EdgeId, usize>,
}

fn missing(what: &str) -> Refusal {
    Refusal::new("topology.edit", what.to_owned())
}

impl Default for BodyEdit {
    fn default() -> Self {
        Self::new()
    }
}

impl BodyEdit {
    /// An edit of a new model with nothing in it.
    pub fn new() -> Self {
        Self {
            model: Model::new(),
            vertices: Vec::new(),
            edges: Vec::new(),
            faces: Vec::new(),
            vertex_at: BTreeMap::new(),
            edge_at: BTreeMap::new(),
        }
    }

    /// An edit of a body. Its entities have their places in the order in which they
    /// were added to the model. Refuses a body with an edge that does not say where
    /// it ends and which part of its curve it is.
    pub fn of(model: &Model, body: BodyId) -> Result<Self, Refusal> {
        let mut vertices = model.vertices_of_body(body);
        let mut edges = model.edges_of_body(body);
        let mut faces = model.faces_of_body(body);
        vertices.sort_unstable();
        edges.sort_unstable();
        faces.sort_unstable();
        for edge in &edges {
            let own = model.edge(*edge);
            if own.start.is_none() || own.end.is_none() || model.edge_range(*edge).is_none() {
                return Err(missing(
                    "an edge does not say which part of its curve it is",
                ));
            }
        }
        Ok(Self {
            vertex_at: vertices.iter().copied().zip(0..).collect(),
            edge_at: edges.iter().copied().zip(0..).collect(),
            model: model.clone(),
            vertices,
            edges,
            faces,
        })
    }

    /// The model with what the edit has added to it so far.
    pub fn model(&self) -> &Model {
        &self.model
    }

    /// The vertices, by place.
    pub fn vertices(&self) -> &[VertexId] {
        &self.vertices
    }

    /// The edges, by place.
    pub fn edges(&self) -> &[EdgeId] {
        &self.edges
    }

    /// The faces, by place.
    pub fn faces(&self) -> &[FaceId] {
        &self.faces
    }

    /// Adds a vertex. `key` names it in reports and between two builds.
    pub fn add_vertex(&mut self, key: &str, position: [Rational; 3]) -> usize {
        let id = self.new_vertex(position);
        self.model.set_vertex_key(id, key);
        self.vertices.push(id);
        self.vertex_at.insert(id, self.vertices.len() - 1);
        self.vertices.len() - 1
    }

    fn new_vertex(&mut self, position: [Rational; 3]) -> VertexId {
        let [x, y, z] = position.map(Into::into);
        let point = PointDef::Explicit(Point3::new(x, y, z));
        let point = self.model.geom_mut().add_point(point);
        self.model.add_vertex(Vertex {
            point,
            tolerance: None,
        })
    }

    /// Adds an edge from one vertex to another, with its parameters there. They may
    /// descend: the edge then runs against its curve.
    pub fn add_edge(
        &mut self,
        key: &str,
        curve: Curve,
        ends: [usize; 2],
        parameters: [Rational; 2],
    ) -> Result<usize, Refusal> {
        let curve = self.model.geom_mut().add_curve(curve);
        let id = self.new_edge(curve, ends, parameters)?;
        self.model.set_edge_key(id, key);
        self.edges.push(id);
        self.edge_at.insert(id, self.edges.len() - 1);
        Ok(self.edges.len() - 1)
    }

    fn new_edge(
        &mut self,
        curve: catallax_shapes::CurveId,
        ends: [usize; 2],
        [from, to]: [Rational; 2],
    ) -> Result<EdgeId, Refusal> {
        let vertex = |place: usize| {
            let found = self.vertices.get(place).copied();
            found.ok_or_else(|| missing("an edge names a vertex that is not there"))
        };
        let [start, end] = [vertex(ends[0])?, vertex(ends[1])?];
        let (sense, range) = match from.cmp(&to) {
            std::cmp::Ordering::Less => (Sense::Same, [from, to]),
            std::cmp::Ordering::Greater => (Sense::Reversed, [to, from]),
            std::cmp::Ordering::Equal => return Err(missing("an edge has no length")),
        };
        Ok(self.model.add_ranged_edge(
            Edge {
                curve,
                sense,
                start: Some(start),
                end: Some(end),
                tolerance: None,
            },
            range,
        ))
    }

    /// Adds a face with its boundaries, the outer one first.
    pub fn add_face(
        &mut self,
        key: &str,
        surface: Surface,
        sense: Sense,
        loops: &[Vec<EdgeUse>],
        origins: Vec<Origin>,
    ) -> Result<usize, Refusal> {
        let surface = self.model.geom_mut().add_surface(surface);
        let id = self.new_face(surface, sense, loops, origins)?;
        self.model.set_face_key(id, key);
        self.faces.push(id);
        Ok(self.faces.len() - 1)
    }

    fn new_face(
        &mut self,
        surface: catallax_shapes::SurfaceId,
        sense: Sense,
        loops: &[Vec<EdgeUse>],
        origins: Vec<Origin>,
    ) -> Result<FaceId, Refusal> {
        let mut rows = Vec::with_capacity(loops.len());
        for row in loops {
            let mut coedges = Vec::with_capacity(row.len());
            for own in row {
                coedges.push(self.new_coedge(own)?);
            }
            rows.push(self.model.add_loop(Loop::Coedges(coedges)));
        }
        let face = Face {
            surface,
            sense,
            loops: rows,
            tolerance: None,
        };
        Ok(self.model.add_named_face(face, origins))
    }

    fn new_coedge(&mut self, own: &EdgeUse) -> Result<CoedgeId, Refusal> {
        let edge = *(self.edges.get(own.edge))
            .ok_or_else(|| missing("a boundary names an edge that is not there"))?;
        let sense = own.sense;
        let path = match &own.copy {
            UseCopy::Foot => None,
            UseCopy::Curve(copy) => Some(TracePath::Curve(copy.clone())),
            // Stored from the low end of the edge's range to the high one.
            UseCopy::Straight([a, b]) => Some(TracePath::Straight(Arc::new(
                if sense == self.model.edge(edge).sense {
                    [a.clone(), b.clone()]
                } else {
                    [b.clone(), a.clone()]
                },
            ))),
        };
        let coedge = Coedge { edge, sense };
        let tag = own.tag.clone();
        Ok(match path {
            Some(path) => self.model.add_traced_coedge(coedge, Trace { path, tag }),
            None => self.model.add_coedge(coedge),
        })
    }

    /// The vertices at the two ends of an edge.
    pub fn edge_ends(&self, edge: usize) -> [usize; 2] {
        let own = self.model.edge(self.edges[edge]);
        [own.start, own.end].map(|end| self.vertex_at[&end.expect("an edge of an edit has ends")])
    }

    /// The parameters of an edge at its two ends.
    pub fn parameters(&self, edge: usize) -> [&Rational; 2] {
        let id = self.edges[edge];
        let [low, high] = self
            .model
            .edge_range(id)
            .expect("an edge of an edit has a range");
        match self.model.edge(id).sense {
            Sense::Same => [low, high],
            Sense::Reversed => [high, low],
        }
    }

    /// The boundaries of a face, as they would be given to [`Self::add_face`].
    pub fn uses(&self, face: usize) -> Result<Vec<Vec<EdgeUse>>, Refusal> {
        let loops = self.model.face(self.faces[face]).loops.iter();
        loops
            .map(|own| match self.model.loop_(*own) {
                Loop::Coedges(coedges) => {
                    Ok(coedges.iter().map(|own| self.edge_use(*own)).collect())
                }
                Loop::Vertex(_) => Err(missing("a face has a point for a boundary")),
            })
            .collect()
    }

    fn edge_use(&self, id: CoedgeId) -> EdgeUse {
        let own = self.model.coedge(id);
        let trace = self.model.trace(id);
        // The direction is that of the edge the coedge was added with.
        let along = own.sense == self.model.edge(own.edge).sense;
        EdgeUse {
            edge: self.edge_at[&own.edge],
            sense: own.sense,
            copy: match trace.map(|trace| &trace.path) {
                None => UseCopy::Foot,
                Some(TracePath::Curve(copy)) => UseCopy::Curve(copy.clone()),
                Some(TracePath::Straight(ends)) => {
                    let [a, b] = ends.as_ref().clone();
                    UseCopy::Straight(if along { [a, b] } else { [b, a] })
                }
            },
            tag: trace.map_or(CopyTag::Independent, |trace| trace.tag.clone()),
        }
    }

    /// Where a use starts and ends in the parameters of a surface. The ends of a curve
    /// are read off it at the ends of its edge, and those of a foot off the edge's two
    /// vertices.
    pub fn use_ends(
        &self,
        surface: &Surface,
        own: &EdgeUse,
        dec: &Decider,
    ) -> Result<UseEnds, Refusal> {
        const BITS: u32 = 128;
        let order = match own.sense {
            Sense::Same => [0, 1],
            Sense::Reversed => [1, 0],
        };
        let place = |end: usize| -> Result<[Rational; 2], Refusal> {
            match &own.copy {
                UseCopy::Straight(ends) => Ok(ends[end].clone()),
                UseCopy::Curve(copy) => {
                    let [u, v, _] =
                        copy.sample(self.parameters(own.edge)[order[end]], BITS, dec)?;
                    Ok([u.mid(), v.mid()])
                }
                UseCopy::Foot => {
                    let vertex = self.vertices[self.edge_ends(own.edge)[order[end]]];
                    let at = self.model.geom().position(self.model.vertex(vertex).point);
                    let at = [
                        dec.enclose_at(&at.x, BITS)?,
                        dec.enclose_at(&at.y, BITS)?,
                        dec.enclose_at(&at.z, BITS)?,
                    ];
                    let uv = surface.parameters_of(&at, dec)?;
                    let uv = uv.ok_or_else(|| missing("a corner has no place on its face"))?;
                    Ok(uv.each_ref().map(Ball::mid))
                }
            }
        };
        Ok([place(0)?, place(1)?])
    }

    /// Gives one end of an edge another vertex and parameter. A straight copy of it keeps
    /// the ends it has until [`Self::set_uses`] changes them.
    pub fn move_end(
        &mut self,
        edge: usize,
        end: usize,
        vertex: usize,
        parameter: Rational,
    ) -> Result<(), Refusal> {
        let (mut ends, old) = (self.edge_ends(edge), self.edges[edge]);
        let mut parameters = self.parameters(edge).map(Clone::clone);
        ends[end] = vertex;
        parameters[end] = parameter;
        let id = self.new_edge(self.model.edge(old).curve, ends, parameters)?;
        if self.model.edge(id).sense != self.model.edge(old).sense {
            return Err(missing("an edge would run the other way"));
        }
        self.model.copy_edge_key(old, id);
        self.edges[edge] = id;
        self.edge_at.insert(id, edge);
        Ok(())
    }

    /// Gives a face other boundaries.
    pub fn set_uses(&mut self, face: usize, loops: &[Vec<EdgeUse>]) -> Result<(), Refusal> {
        let surface = self.model.face(self.faces[face]).surface;
        self.replace_face(face, surface, loops)
    }

    /// Puts a face on another surface. Nothing says any more that one copy of its
    /// edges was made from the other.
    pub fn set_surface(&mut self, face: usize, surface: Surface) -> Result<(), Refusal> {
        let mut loops = self.uses(face)?;
        for own in loops.iter_mut().flatten() {
            own.tag = CopyTag::Independent;
        }
        let surface = self.model.geom_mut().add_surface(surface);
        self.replace_face(face, surface, &loops)
    }

    fn replace_face(
        &mut self,
        face: usize,
        surface: catallax_shapes::SurfaceId,
        loops: &[Vec<EdgeUse>],
    ) -> Result<(), Refusal> {
        let old = self.faces[face];
        let origins = self.model.face_origins(old).to_vec();
        let id = self.new_face(surface, self.model.face(old).sense, loops, origins)?;
        self.model.copy_face_key(old, id);
        self.faces[face] = id;
        Ok(())
    }

    /// Takes a face out. The places of the faces after it move down by one.
    pub fn remove_face(&mut self, face: usize) {
        self.faces.remove(face);
    }

    /// Adds the body, with its faces in these shells, and gives back the model.
    /// Vertices and edges that no face uses are not part of it.
    pub fn finish(mut self, kind: BodyKind, shells: &Shells) -> Result<(Model, BodyId), Refusal> {
        for face in 0..self.faces.len() {
            let loops = &self.model.face(self.faces[face]).loops;
            let changed = loops.iter().any(|own| match self.model.loop_(*own) {
                Loop::Coedges(coedges) => coedges.iter().any(|own| {
                    let edge = self.model.coedge(*own).edge;
                    self.edges[self.edge_at[&edge]] != edge
                }),
                Loop::Vertex(_) => false,
            });
            if changed {
                let loops = self.uses(face)?;
                self.set_uses(face, &loops)?;
            }
        }
        let mut lumps = Vec::with_capacity(shells.len());
        for lump in shells {
            let mut own = Vec::with_capacity(lump.len());
            for shell in lump {
                let faces = shell.iter().map(|face| self.faces.get(*face).copied());
                let faces = faces
                    .collect::<Option<Vec<_>>>()
                    .ok_or_else(|| missing("a shell names a face that is not there"))?;
                own.push(self.model.add_shell(Shell { faces }));
            }
            lumps.push(self.model.add_lump(Lump { shells: own }));
        }
        let body = self.model.add_body(Body {
            kind,
            lumps,
            wires: Vec::new(),
            marks: MarkLog::new(),
        });
        Ok((self.model, body))
    }
}

impl Model {
    /// Names a vertex for reports and for finding it again in another build.
    pub fn set_vertex_key(&mut self, vertex: VertexId, key: &str) {
        self.note(|| crate::model::TopoOp::VertexKey(vertex, key.into()));
        self.vertex(vertex);
        self.vertex_keys.insert(vertex, Arc::new(key.to_owned()));
    }

    /// Names an edge for reports and for finding it again in another build.
    pub fn set_edge_key(&mut self, edge: EdgeId, key: &str) {
        self.note(|| crate::model::TopoOp::EdgeKey(edge, key.into()));
        self.edge(edge);
        self.edge_keys.insert(edge, Arc::new(key.to_owned()));
    }

    /// Names a face for reports and for finding it again in another build.
    pub fn set_face_key(&mut self, face: FaceId, key: &str) {
        self.note(|| crate::model::TopoOp::FaceKey(face, key.into()));
        self.face(face);
        self.face_keys.insert(face, Arc::new(key.to_owned()));
    }

    /// The name its maker gave a vertex.
    pub fn vertex_key(&self, vertex: VertexId) -> Option<&str> {
        self.vertex(vertex);
        self.vertex_keys.get(&vertex).map(|key| key.as_str())
    }

    /// The name its maker gave an edge.
    pub fn edge_key(&self, edge: EdgeId) -> Option<&str> {
        self.edge(edge);
        self.edge_keys.get(&edge).map(|key| key.as_str())
    }

    /// The name its maker gave a face.
    pub fn face_key(&self, face: FaceId) -> Option<&str> {
        self.face(face);
        self.face_keys.get(&face).map(|key| key.as_str())
    }

    fn copy_edge_key(&mut self, from: EdgeId, to: EdgeId) {
        if let Some(key) = self.edge_keys.get(&from).cloned() {
            self.set_edge_key(to, &key);
        }
    }

    fn copy_face_key(&mut self, from: FaceId, to: FaceId) {
        if let Some(key) = self.face_keys.get(&from).cloned() {
            self.set_face_key(to, &key);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_shapes::{Line, Plane, Vector3};

    fn q(n: i64) -> Rational {
        Rational::from_i64(n)
    }

    fn v(x: i64, y: i64, z: i64) -> Vector3 {
        Vector3::new(q(x).into(), q(y).into(), q(z).into())
    }

    /// A flat square with the corners 0 and 4, its edges from corner to corner.
    fn square() -> BodyEdit {
        let mut edit = BodyEdit::new();
        let corners = [[0, 0], [4, 0], [4, 4], [0, 4]];
        for (k, [x, y]) in corners.into_iter().enumerate() {
            edit.add_vertex(&format!("v{k}"), [q(x), q(y), q(0)]);
        }
        let mut row = Vec::new();
        for k in 0..4 {
            let ([x, y], [a, b]) = (corners[k], corners[(k + 1) % 4]);
            let line = Line {
                origin: Point3::new(q(x).into(), q(y).into(), q(0).into()),
                dir: v(a - x, b - y, 0),
            };
            let ends = [k, (k + 1) % 4];
            let edge = edit
                .add_edge(&format!("e{k}"), Curve::Line(line), ends, [q(0), q(1)])
                .unwrap();
            row.push(EdgeUse::new(edge, Sense::Same, UseCopy::Foot));
        }
        let plane = Plane {
            origin: Point3::origin(),
            normal: v(0, 0, 1),
            ref_dir: v(1, 0, 0),
        };
        edit.add_face(
            "top",
            Surface::Plane(plane),
            Sense::Same,
            &[row],
            Vec::new(),
        )
        .unwrap();
        edit
    }

    #[test]
    fn a_moved_end_reaches_every_face_and_leaves_the_first_body_alone() {
        let (model, first) = (square().finish(BodyKind::Surface, &vec![vec![vec![0]]])).unwrap();
        assert!(crate::check::structure(&model, first).is_empty());
        let mut edit = BodyEdit::of(&model, first).unwrap();
        let corner = edit.add_vertex("cut", [q(2), q(0), q(0)]);
        let half = Rational::from_ratio(1, 2).unwrap();
        edit.move_end(0, 1, corner, half.clone()).unwrap();
        edit.move_end(1, 0, corner, q(-1)).unwrap();
        assert_eq!(edit.edge_ends(0), [0, 4]);
        assert_eq!(edit.parameters(0), [&q(0), &half]);
        // The boundary still names the edge by its place.
        assert_eq!(edit.uses(0).unwrap()[0][0].edge, 0);
        let (model, second) = edit
            .finish(BodyKind::Surface, &vec![vec![vec![0]]])
            .unwrap();
        let ends = |body| {
            let edges = model.edges_of_body(body);
            let named = edges.into_iter().find(|e| model.edge_key(*e) == Some("e0"));
            let end = model.edge(named.unwrap()).end.unwrap();
            model.vertex_key(end).unwrap().to_owned()
        };
        assert_eq!([ends(first), ends(second)], ["v1", "cut"]);
        for body in [first, second] {
            assert!(crate::check::structure(&model, body).is_empty());
        }
    }

    #[test]
    fn what_is_given_is_read_back() {
        let edit = square();
        let surface = edit
            .model()
            .geom()
            .surface(edit.model().face(edit.faces()[0]).surface);
        let (given, surface) = (edit.uses(0).unwrap(), surface.clone());
        let (model, body) = edit
            .finish(BodyKind::Surface, &vec![vec![vec![0]]])
            .unwrap();
        let read = BodyEdit::of(&model, body).unwrap();
        for (a, b) in given[0].iter().zip(&read.uses(0).unwrap()[0]) {
            assert_eq!((a.edge, a.sense), (b.edge, b.sense));
        }
        // The first side runs from the first corner to the second.
        let first = &given[0][0];
        let ends = read.use_ends(&surface, first, &Decider::default()).unwrap();
        assert_eq!(ends, [[q(0), q(0)], [q(4), q(0)]]);
    }
}
