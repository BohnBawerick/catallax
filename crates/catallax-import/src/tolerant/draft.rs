//! A body while it is read: its faces, edges and corners as the file declares them, by
//! number, with what repair and measuring find on the way.
//!
//! It lives only as long as the reading. What is kept of an opened body is the solid it
//! becomes and what was found out about it.

use std::collections::BTreeMap;

use catallax_numbers::{Decider, Rational};

use super::{Error, ToleranceOptions, invalid};
use crate::{
    Curve, Face, FaceLoop, ImportRefusal, OrientedEdge, StepFile, Surface, Vertex,
    geometry_source::{EntityId, ParsedStep, Topology, adapter::BodyDefinition},
};

/// A corner.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct DraftVertex {
    /// Its name and place, in millimetres.
    pub source: Vertex,
    pub tolerance_mm: Rational,
    /// How far repair moved it from where the file has it.
    pub moved_mm: Rational,
    /// The tolerance that repair needs of it, zero where it needs none.
    pub repaired_mm: Rational,
}

/// An edge, whichever way its faces use it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct DraftEdge {
    pub name: String,
    /// The file's curve, or what was drawn in its place where `redrawn`.
    pub curve: Curve,
    /// Whether the edge runs the way its curve does.
    pub curve_same_sense: bool,
    /// Its start and end.
    pub vertices: [usize; 2],
    pub tolerance_mm: Rational,
    /// The tolerance that repair needs of it, zero where it needs none.
    pub repaired_mm: Rational,
    /// The part of its curve that it is, in the curve's own parameter.
    pub source_range: Option<[Rational; 2]>,
    /// Whether `curve` was drawn between the edge's corners when one of them was put where
    /// its faces say it is: where flats meet, at the tip of a cone or the pole of a ball.
    /// The file's own curve misses that place.
    pub redrawn: bool,
}

impl DraftEdge {
    /// The entity of the file that carries this edge. `None` where the file names
    /// none, or where the edge was redrawn: `curve` carries it then.
    pub(crate) fn source_curve(
        &self,
        parsed: &ParsedStep,
        dec: &mut Decider,
    ) -> Result<Option<EntityId>, ImportRefusal> {
        let entity = self.name.strip_prefix('#').and_then(|id| id.parse().ok());
        let Some(entity) = entity.filter(|_| !self.redrawn) else {
            return Ok(None);
        };
        Ok(match parsed.topology(entity, dec)? {
            Topology::Edge { curve, .. } => curve,
            _ => None,
        })
    }
}

/// A use of an edge in a loop.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct DraftUse {
    pub edge: usize,
    pub forward: bool,
}

/// A loop as the file lists it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct DraftLoop {
    /// Whether the file calls it the outer one.
    pub outer: bool,
    pub orientation: bool,
    pub edges: Vec<DraftUse>,
    /// The one corner of a loop without edges.
    pub vertex: Option<usize>,
}

/// A face.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct DraftFace {
    pub name: String,
    pub surface: Surface,
    pub same_sense: bool,
    pub loops: Vec<DraftLoop>,
}

/// A shell. That the file calls it closed does not make it so.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct DraftShell {
    pub name: String,
    pub declared_closed: bool,
    pub faces: Vec<DraftFace>,
}

/// A body while it is read.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Draft {
    pub name: String,
    pub declared_solid: bool,
    pub shells: Vec<DraftShell>,
    pub vertices: Vec<DraftVertex>,
    pub edges: Vec<DraftEdge>,
    pub options: ToleranceOptions,
    /// The largest tolerance of any of its parts.
    pub maximum_attained_mm: Rational,
    pub vertex_indices: BTreeMap<String, usize>,
    pub edge_indices: BTreeMap<String, usize>,
}

impl Draft {
    pub(crate) fn new(name: &str, declared_solid: bool, options: &ToleranceOptions) -> Self {
        Self {
            name: name.into(),
            declared_solid,
            shells: Vec::new(),
            vertices: Vec::new(),
            edges: Vec::new(),
            options: options.clone(),
            maximum_attained_mm: Rational::zero(),
            vertex_indices: BTreeMap::new(),
            edge_indices: BTreeMap::new(),
        }
    }

    /// A body from its declarations.
    pub(crate) fn decoded(
        definition: BodyDefinition,
        options: &ToleranceOptions,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let mut body = Self::new(&definition.name, definition.solid, options);
        for shell in definition.shells {
            body.shell(&shell.name, shell.closed, &shell.faces, dec)?;
        }
        Ok(body)
    }

    /// Whether two faces meet at every edge, or one meets itself, as the body stands.
    pub(crate) fn closes(&self) -> bool {
        let faces = self.shells.iter().flat_map(|shell| &shell.faces);
        let mut uses = vec![0usize; self.edges.len()];
        for usage in faces
            .flat_map(|face| &face.loops)
            .flat_map(|own| &own.edges)
        {
            uses[usage.edge] += 1;
        }
        uses.iter().all(|&uses| uses == 0 || uses == 2)
    }

    /// How far repair moved a corner of the body at most.
    pub(crate) fn moved_mm(&self) -> Rational {
        let moved = self.vertices.iter().map(|vertex| vertex.moved_mm.clone());
        moved.max().unwrap_or_else(Rational::zero)
    }

    /// Gives a corner the tolerance that repair needs of it.
    pub(crate) fn grow_vertex(&mut self, index: usize, required_mm: &Rational) {
        let vertex = &mut self.vertices[index];
        if *required_mm <= vertex.tolerance_mm {
            return;
        }
        vertex.tolerance_mm.clone_from(required_mm);
        vertex.repaired_mm.clone_from(required_mm);
        if *required_mm > self.maximum_attained_mm {
            self.maximum_attained_mm.clone_from(required_mm);
        }
    }

    /// Gives an edge the tolerance that repair needs of it. A corner is at least as loose
    /// as the edges at it.
    pub(crate) fn grow_edge(&mut self, index: usize, required_mm: &Rational) {
        let edge = &mut self.edges[index];
        if *required_mm <= edge.tolerance_mm {
            return;
        }
        edge.tolerance_mm.clone_from(required_mm);
        edge.repaired_mm.clone_from(required_mm);
        for vertex in edge.vertices {
            self.grow_vertex(vertex, required_mm);
        }
    }

    fn vertex(&mut self, source: &Vertex, dec: &mut Decider) -> Result<usize, Error> {
        dec.charge_work(1 + source.name.len() as u64)?;
        if let Some(&index) = self.vertex_indices.get(&source.name) {
            if self.vertices[index].source != *source {
                return Err(invalid("one vertex name describes different geometry"));
            }
            return Ok(index);
        }
        let index = self.vertices.len();
        self.vertex_indices.insert(source.name.clone(), index);
        self.vertices.push(DraftVertex {
            source: source.clone(),
            tolerance_mm: self.options.initial_mm.clone(),
            moved_mm: Rational::zero(),
            repaired_mm: Rational::zero(),
        });
        if self.options.initial_mm > self.maximum_attained_mm {
            self.maximum_attained_mm = self.options.initial_mm.clone();
        }
        Ok(index)
    }

    fn edge(&mut self, source: &OrientedEdge, dec: &mut Decider) -> Result<usize, Error> {
        dec.charge_work(1 + source.edge.len() as u64)?;
        if let Curve::BSpline(spline) = &source.curve {
            dec.charge_work(
                (spline.geometry.knots().len() + 4 * spline.geometry.controls().len()) as u64,
            )?;
        }
        let vertices = [
            self.vertex(&source.start, dec)?,
            self.vertex(&source.end, dec)?,
        ];
        if let Some(&index) = self.edge_indices.get(&source.edge) {
            let edge = &self.edges[index];
            if edge.vertices != vertices
                || edge.curve != source.curve
                || edge.curve_same_sense != source.curve_same_sense
            {
                return Err(invalid(
                    "one edge name describes different geometry or endpoints",
                ));
            }
            return Ok(index);
        }
        let index = self.edges.len();
        self.edge_indices.insert(source.edge.clone(), index);
        self.edges.push(DraftEdge {
            name: source.edge.clone(),
            curve: source.curve.clone(),
            curve_same_sense: source.curve_same_sense,
            vertices,
            tolerance_mm: self.options.initial_mm.clone(),
            repaired_mm: Rational::zero(),
            source_range: None,
            redrawn: false,
        });
        Ok(index)
    }

    fn boundary(&mut self, source: &FaceLoop, dec: &mut Decider) -> Result<DraftLoop, Error> {
        let mut edges = Vec::new();
        for edge in &source.edges {
            edges.push(DraftUse {
                edge: self.edge(edge, dec)?,
                forward: edge.forward,
            });
        }
        Ok(DraftLoop {
            outer: source.outer,
            orientation: source.orientation,
            edges,
            vertex: source
                .vertex
                .as_ref()
                .map(|v| self.vertex(v, dec))
                .transpose()?,
        })
    }

    pub(crate) fn shell(
        &mut self,
        name: &str,
        closed: bool,
        faces: &[Face],
        dec: &mut Decider,
    ) -> Result<(), Error> {
        let mut result = Vec::new();
        for face in faces {
            dec.charge_work(1)?;
            if let Surface::BSpline(spline) = &face.surface {
                let knots: usize = (spline.geometry.knots().iter()).map(|own| own.len()).sum();
                dec.charge_work((knots + 4 * spline.geometry.controls().len()) as u64)?;
            }
            let mut loops = Vec::new();
            for boundary in &face.loops {
                loops.push(self.boundary(boundary, dec)?);
            }
            result.push(DraftFace {
                name: face.name.clone(),
                surface: face.surface.clone(),
                same_sense: face.same_sense,
                loops,
            });
        }
        self.shells.push(DraftShell {
            name: name.into(),
            declared_closed: closed,
            faces: result,
        });
        Ok(())
    }

    /// The body with every edge written out where a loop uses it, in the file's units.
    pub(crate) fn definition(
        &self,
        mm_per_unit: &Rational,
        dec: &mut Decider,
    ) -> Result<StepFile, Error> {
        let mut shells = Vec::new();
        for shell in &self.shells {
            let mut faces = Vec::new();
            for face in &shell.faces {
                dec.charge_work(1)?;
                let mut loops = Vec::new();
                for boundary in &face.loops {
                    dec.charge_work(boundary.edges.len() as u64)?;
                    let edges = boundary.edges.iter().map(|usage| {
                        let edge = &self.edges[usage.edge];
                        let [start, end] = edge.vertices.map(|v| self.vertices[v].source.clone());
                        OrientedEdge {
                            edge: edge.name.clone(),
                            curve: edge.curve.clone(),
                            curve_same_sense: edge.curve_same_sense,
                            forward: usage.forward,
                            start,
                            end,
                        }
                    });
                    loops.push(FaceLoop {
                        outer: boundary.outer,
                        orientation: boundary.orientation,
                        edges: edges.collect(),
                        vertex: boundary.vertex.map(|v| self.vertices[v].source.clone()),
                    });
                }
                faces.push(Face {
                    name: face.name.clone(),
                    surface: face.surface.clone(),
                    same_sense: face.same_sense,
                    loops,
                });
            }
            shells.push(crate::SurfaceShell {
                name: shell.name.clone(),
                closed: shell.declared_closed,
                faces,
            });
        }
        Ok(super::declared::file_of(
            BodyDefinition {
                name: self.name.clone(),
                solid: self.declared_solid,
                shells,
            },
            mm_per_unit,
        ))
    }
}
