//! The B-rep of an imported closed mesh, RECIPE.md section 4.19.
//!
//! [`ClosedMesh::read`] has already proved the surface closed, consistently
//! oriented and free of crossings, exactly and once for the whole mesh. The
//! construction here therefore proves nothing face by face. It merges each
//! edge-connected set of coplanar triangles into one planar face, records the
//! exact incidences it creates, and costs time linear in the triangle count.

use std::collections::HashMap;
use std::sync::Arc;

use catallax_import::mesh::{ClosedMesh, PlanarFace};
use catallax_numbers::{Decider, Rational, Refusal};
use catallax_recipe::{Origin, Role, StepId};
use catallax_shapes::{Curve, Isometry, Line, Plane, Point3, PointDef, RPoint3, Surface};
use catallax_topology::{
    Body, BodyId, BodyKind, EdgeId, Lump, Model, Sense, Shell, Vertex, VertexId,
};

struct Builder<'a> {
    mesh: &'a ClosedMesh,
    points: Vec<RPoint3>,
    /// The same points as shared exact reals: every use clones the handle.
    reals: Vec<Point3>,
    vertices: Vec<VertexId>,
    edges: HashMap<(u32, u32), EdgeId>,
    names: &'a FaceNames,
}

impl Builder<'_> {
    fn edge(&mut self, model: &mut Model, a: u32, b: u32) -> (EdgeId, Sense) {
        let key = (a.min(b), a.max(b));
        let (points, reals, vertices) = (&self.points, &self.reals, &self.vertices);
        let edge = *self.edges.entry(key).or_insert_with(|| {
            let (start, end) = (&points[key.0 as usize], &points[key.1 as usize]);
            let curve = model.geom_mut().add_curve(Curve::Line(Line {
                origin: reals[key.0 as usize].clone(),
                dir: end.minus(start).to_real(),
            }));
            model.add_edge(catallax_topology::Edge {
                curve,
                sense: Sense::Same,
                start: Some(vertices[key.0 as usize]),
                end: Some(vertices[key.1 as usize]),
                tolerance: None,
            })
        });
        (edge, if a < b { Sense::Same } else { Sense::Reversed })
    }

    /// One planar face through its first triangle's plane.
    fn face(&mut self, model: &mut Model, face: &PlanarFace) -> catallax_topology::FaceId {
        let first = face.triangles[0] as usize;
        let corners = self.mesh.triangles()[first];
        let [a, b, c] = corners.map(|v| &self.points[v as usize]);
        let (ab, ac) = (b.minus(a), c.minus(a));
        let plane = Plane {
            origin: self.reals[corners[0] as usize].clone(),
            normal: ab.cross(&ac).to_real(),
            ref_dir: ab.to_real(),
        };
        let paths = face
            .loops
            .iter()
            .map(|lp| {
                (0..lp.len())
                    .map(|i| self.edge(model, lp[i], lp[(i + 1) % lp.len()]))
                    .collect()
            })
            .collect();
        crate::extrude::face(
            model,
            Surface::Plane(plane),
            Sense::Same,
            paths,
            None,
            vec![self.names.origins[self.names.labels[first] as usize].clone()],
        )
    }
}

/// What the faces of a mesh body are called.
#[derive(Clone, Debug)]
pub(crate) struct FaceNames {
    /// The origins, each once.
    pub origins: Arc<[Origin]>,
    /// Each triangle's index into them.
    pub labels: Arc<[u32]>,
}

/// Builds the solid of an imported mesh. Each planar face gets its own origin,
/// keyed by its first triangle in the file. Returns the body, the sum over axes
/// of the largest absolute coordinate, which bounds the body for later
/// operations, and the names for the mesh steps that follow.
pub(crate) fn build(
    model: &mut Model,
    mesh: &ClosedMesh,
    placement: &Isometry,
    step: &StepId,
    dec: &mut Decider,
) -> Result<(BodyId, Rational, FaceNames), Refusal> {
    let faces = mesh.planar_faces(&[], dec)?;
    let mut labels = vec![0; mesh.triangles().len()];
    for (label, face) in faces.iter().enumerate() {
        for &t in &face.triangles {
            labels[t as usize] = label as u32;
        }
    }
    let names = FaceNames {
        origins: faces
            .iter()
            .map(|face| Origin {
                step: step.clone(),
                role: Role::Imported { key: face.key() },
            })
            .collect(),
        labels: labels.into(),
    };
    let (body, radius) = build_faces(model, mesh, placement, &faces, &names, dec)?;
    Ok((body, radius, names))
}

/// Builds the solid of a mesh whose triangles already have names. Coplanar
/// triangles join one face only when they share an origin, so a mesh Boolean's
/// faces keep the names of the faces they came from.
pub(crate) fn build_named(
    model: &mut Model,
    mesh: &ClosedMesh,
    names: &FaceNames,
    dec: &mut Decider,
) -> Result<(BodyId, Rational), Refusal> {
    let faces = mesh.planar_faces(&names.labels, dec)?;
    build_faces(model, mesh, &Isometry::identity(), &faces, names, dec)
}

fn build_faces(
    model: &mut Model,
    mesh: &ClosedMesh,
    placement: &Isometry,
    faces: &[PlanarFace],
    names: &FaceNames,
    dec: &mut Decider,
) -> Result<(BodyId, Rational), Refusal> {
    let triangles = mesh.triangles();
    if triangles.is_empty() {
        return Ok((catallax_topology::empty(model), Rational::zero()));
    }
    let points = (0..mesh.vertex_count() as u32)
        .map(|v| {
            // Scaling and placing one vertex is about thirty exact operations
            // on numbers the size of its coordinates.
            let size = mesh
                .file_vertex(v)
                .iter()
                .map(|x| (x.numerator().bit_length() + x.denominator().bit_length()) / 64 + 1)
                .max()
                .unwrap_or(1);
            dec.charge_work(30u64.saturating_mul(size.saturating_mul(size)))?;
            let [x, y, z] = mesh.vertex(v);
            placement
                .apply_rational_point(&RPoint3::new(x, y, z))
                .ok_or_else(|| {
                    Refusal::new(
                        "import.mesh-pose",
                        "a mesh pose must be an exact rational motion",
                    )
                })
        })
        .collect::<Result<Vec<_>, _>>()?;
    let radius = (0..3).fold(Rational::zero(), |sum, axis| {
        let largest = points
            .iter()
            .map(|p| [&p.x, &p.y, &p.z][axis].abs())
            .max()
            .expect("a nonempty mesh has vertices");
        sum + largest
    });
    let reals: Vec<Point3> = points.iter().map(RPoint3::to_real).collect();
    let vertices = reals
        .iter()
        .map(|p| {
            let point = model.geom_mut().add_point(PointDef::Explicit(p.clone()));
            model.add_vertex(Vertex {
                point,
                tolerance: None,
            })
        })
        .collect();
    let mut builder = Builder {
        mesh,
        points,
        reals,
        vertices,
        edges: HashMap::new(),
        names,
    };

    let mut shell_of = vec![0usize; triangles.len()];
    for (i, shell) in mesh.shells().iter().enumerate() {
        for &t in &shell.triangles {
            shell_of[t as usize] = i;
        }
    }
    let mut shell_faces = vec![Vec::new(); mesh.shells().len()];
    for face in faces {
        let built = builder.face(model, face);
        shell_faces[shell_of[face.triangles[0] as usize]].push(built);
    }
    let shells: Vec<_> = shell_faces
        .into_iter()
        .map(|faces| model.add_shell(Shell { faces }))
        .collect();
    let lumps = mesh
        .lumps()
        .into_iter()
        .map(|(outer, cavities)| {
            let shells = std::iter::once(outer)
                .chain(cavities)
                .map(|s| shells[s])
                .collect();
            model.add_lump(Lump { shells })
        })
        .collect();
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps,
        wires: Vec::new(),
        marks: Default::default(),
    });
    Ok((body, radius))
}
