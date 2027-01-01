//! A body as plain tables, so that a test can write one down and break it.
#![allow(dead_code)]
use catallax_numbers::{Decider, Rational, Refusal};
use catallax_shapes::{BSplineCurve, Curve, Surface};
use catallax_topology::numerical::{CopyTag, FittedBody, NumericalOptions};
use catallax_topology::{BodyEdit, BodyKind, EdgeUse, Sense, UseCopy};

/// The tolerance and no cap of its own for a vertex.
pub fn within(tolerance_mm: &str) -> NumericalOptions {
    NumericalOptions {
        tolerance_mm: Rational::parse(tolerance_mm).unwrap(),
        vertex_tolerance_mm: None,
    }
}

#[derive(Clone, Debug)]
pub struct PartVertex {
    pub key: String,
    pub position: [Rational; 3],
}

#[derive(Clone, Debug)]
pub struct PartEdge {
    pub key: String,
    pub curve: Curve,
    pub vertices: [usize; 2],
    pub parameters: [Rational; 2],
}

/// A use of an edge, from one place on the face to another: straight, or along a curve of
/// its own.
#[derive(Clone, Debug)]
pub struct PartUse {
    pub edge: usize,
    pub sense: Sense,
    pub uv: [[Rational; 2]; 2],
    pub curve: Option<BSplineCurve>,
    pub tag: CopyTag,
}

impl PartUse {
    pub fn new(edge: usize, sense: Sense, uv: [[Rational; 2]; 2]) -> Self {
        Self {
            edge,
            sense,
            uv,
            curve: None,
            tag: CopyTag::Independent,
        }
    }
}

#[derive(Clone, Debug)]
pub struct PartFace {
    pub key: String,
    pub surface: Surface,
    pub sense: Sense,
    pub loops: Vec<Vec<PartUse>>,
}

#[derive(Clone, Debug, Default)]
pub struct Parts {
    pub vertices: Vec<PartVertex>,
    pub edges: Vec<PartEdge>,
    pub faces: Vec<PartFace>,
}

/// A curve that one use of an edge follows on its face, by where the use is.
#[derive(Clone, Debug)]
pub struct PartCopy {
    pub face: String,
    pub boundary: usize,
    pub use_index: usize,
    pub edge: String,
    pub curve: BSplineCurve,
    pub tag: CopyTag,
}

impl Parts {
    /// The parts with these curves on their uses.
    pub fn with(mut self, copies: Vec<PartCopy>) -> Self {
        for copy in copies {
            let face = self.faces.iter_mut().find(|face| face.key == copy.face);
            let own = &mut face.unwrap().loops[copy.boundary][copy.use_index];
            assert_eq!(self.edges[own.edge].key, copy.edge);
            (own.curve, own.tag) = (Some(copy.curve), copy.tag);
        }
        self
    }

    /// The body laid out. On a plane a use is the foot of its edge, unless `stated`, which
    /// keeps the places that the table gives.
    pub fn laid(&self, stated: bool) -> Result<BodyEdit, Refusal> {
        let mut edit = BodyEdit::new();
        for vertex in &self.vertices {
            edit.add_vertex(&vertex.key, vertex.position.clone());
        }
        for edge in &self.edges {
            let parameters = edge.parameters.clone();
            edit.add_edge(&edge.key, edge.curve.clone(), edge.vertices, parameters)?;
        }
        for face in &self.faces {
            let flat = matches!(face.surface, Surface::Plane(_)) && !stated;
            let own = |own: &PartUse| {
                let copy = match &own.curve {
                    _ if flat => UseCopy::Foot,
                    Some(curve) => UseCopy::Curve(curve.clone()),
                    None => UseCopy::Straight(own.uv.clone()),
                };
                EdgeUse {
                    tag: own.tag.clone(),
                    ..EdgeUse::new(own.edge, own.sense, copy)
                }
            };
            let loops: Vec<Vec<_>> = face
                .loops
                .iter()
                .map(|row| row.iter().map(own).collect())
                .collect();
            let surface = face.surface.clone();
            edit.add_face(&face.key, surface, face.sense, &loops, Vec::new())?;
        }
        Ok(edit)
    }

    /// The solid they bound, measured.
    pub fn solid(
        &self,
        options: NumericalOptions,
        dec: &mut Decider,
    ) -> Result<FittedBody, Refusal> {
        let edit = self.laid(false)?;
        let shells = edit.solid_shells(dec)?;
        FittedBody::measured(edit, BodyKind::Solid, &shells, options, dec)
    }

    /// The open sheet they make, measured.
    pub fn sheet(
        &self,
        options: NumericalOptions,
        dec: &mut Decider,
    ) -> Result<FittedBody, Refusal> {
        let edit = self.laid(false)?;
        let shells = vec![vec![(0..self.faces.len()).collect()]];
        FittedBody::measured(edit, BodyKind::Surface, &shells, options, dec)
    }
}
