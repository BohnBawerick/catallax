//! The B-rep of an imported closed mesh, RECIPE.md section 4.19.
//!
//! [`ClosedMesh::read`] has already proved the surface closed, consistently
//! oriented and free of crossings, exactly and once for the whole mesh. The
//! construction here therefore proves nothing face by face. It merges each
//! edge-connected set of coplanar triangles into one planar face, records the
//! exact incidences it creates, and costs time linear in the triangle count.

use std::collections::{BTreeMap, HashMap, HashSet};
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
    /// Each triangle's number in the file it came from.
    pub numbers: Arc<[u32]>,
}

impl FaceNames {
    /// The names once a mesh step has moved corners or cut triangles. A name
    /// belongs to one plane. Where its triangles now make faces that share an
    /// edge or lie in different planes, the name ends: each of those faces gets
    /// one of its own, the old key and the number of its first triangle in the
    /// file. Pieces of one plane that lie apart keep the name, as the pieces of
    /// any cut face do.
    fn after_step(
        self,
        mesh: &ClosedMesh,
        faces: &[PlanarFace],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        dec.charge_work(mesh.triangles().len() as u64)?;
        let mut face_of = vec![0; self.labels.len()];
        let mut pieces: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for (index, face) in faces.iter().enumerate() {
            for &t in &face.triangles {
                face_of[t as usize] = index;
            }
            let label = self.labels[face.triangles[0] as usize];
            pieces.entry(label).or_default().push(index);
        }
        pieces.retain(|_, pieces| pieces.len() > 1);
        let mut ended = Vec::new();
        for (label, pieces) in pieces {
            let first = faces[pieces[0]].triangles[0];
            let meets = pieces.iter().any(|&piece| {
                faces[piece].triangles.iter().any(|&t| {
                    (0..3).any(|slot| {
                        let u = mesh.twin(t, slot) as usize;
                        face_of[u] != piece && self.labels[u] == label
                    })
                })
            });
            let mut apart = meets;
            for &piece in &pieces[1..] {
                apart = apart || !mesh.coplanar(first, faces[piece].triangles[0], dec)?;
            }
            if apart {
                ended.push((label, pieces));
            }
        }
        if ended.is_empty() {
            return Ok(self);
        }
        let mut origins = self.origins.to_vec();
        let mut labels = self.labels.to_vec();
        let mut taken: HashSet<Origin> = origins.iter().cloned().collect();
        for (label, pieces) in ended {
            let old = origins[label as usize].clone();
            let Role::Imported { key } = &old.role else {
                unreachable!("a mesh face is named by its key in the file");
            };
            for piece in pieces {
                let triangles = &faces[piece].triangles;
                let number = triangles.iter().map(|&t| self.numbers[t as usize]).min();
                let number = number.expect("a face has triangles");
                // Cutting can leave one triangle of the file in several pieces.
                let fresh = (1..)
                    .map(|copy| Origin {
                        step: old.step.clone(),
                        role: Role::Imported {
                            key: match copy {
                                1 => format!("{key}.{number}"),
                                _ => format!("{key}.{number}-{copy}"),
                            },
                        },
                    })
                    .find(|origin| !taken.contains(origin))
                    .expect("the counter does not end");
                for &t in triangles {
                    catallax_numbers::tick();
                    labels[t as usize] = origins.len() as u32;
                }
                taken.insert(fresh.clone());
                origins.push(fresh);
            }
        }
        Ok(Self {
            origins: origins.into(),
            labels: labels.into(),
            numbers: self.numbers,
        })
    }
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
        numbers: (0..mesh.triangles().len() as u32).collect(),
    };
    let (body, radius) = build_faces(model, mesh, placement, &faces, &names, dec)?;
    Ok((body, radius, names))
}

/// Builds the solid a mesh step made of triangles that already have names.
/// Coplanar triangles join one face only when they share an origin, so the
/// faces keep the names of the faces they came from, except those that
/// [`FaceNames::after_step`] ends. Returns the names with those replaced.
pub(crate) fn build_named(
    model: &mut Model,
    mesh: &ClosedMesh,
    names: FaceNames,
    dec: &mut Decider,
) -> Result<(BodyId, Rational, FaceNames), Refusal> {
    let faces = mesh.planar_faces(&names.labels, dec)?;
    let names = names.after_step(mesh, &faces, dec)?;
    let still = Isometry::identity();
    let (body, radius) = build_faces(model, mesh, &still, &faces, &names, dec)?;
    Ok((body, radius, names))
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
