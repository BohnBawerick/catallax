//! Fitted bodies held as one body of the model: how a maker's faces become
//! one, what the recipe answers with, and what a later warp reads back.

use crate::deform::DeformBounds;
use crate::{EvaluationCheckpoint, OffsetBounds};
use catallax_import::tolerant::edit::{EditSolid, Published};
use catallax_import::tolerant::opened::OpenedStep;
use catallax_numbers::{Decider, MarkLog, NumericalEvidence, Rational, Real, Refusal};
use catallax_recipe::{Origin, Recipe, StepId};
use catallax_shapes::{Point3, PointDef};
use catallax_topology::numerical::tolerance::BodyFrame;
use catallax_topology::numerical::{
    Admission, CopyTag, NumericalDefinition, NumericalEdge, NumericalFace, NumericalNativeTrim,
    NumericalOptions, NumericalTrim, NumericalVertex,
};
use catallax_topology::{
    Body, BodyId, BodyKind, Coedge, Edge, EdgeId, EntityCounts, Face, FaceId, Loop, Lump, Model,
    Sense, Shell, Trace, TracePath, Vertex, VertexId,
};
use std::collections::BTreeMap;
use std::sync::Arc;

/// What a recipe makes: one body of a model with the recipe that built it. An exact one
/// states no tolerance and keeps the checkpoint that later steps go on from.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct ModelBody {
    recipe: Arc<Recipe>,
    /// The body as one of a model, where no file holds it.
    model: Option<Model>,
    body: Option<BodyId>,
    tolerance_mm: Rational,
    deformation: Option<Arc<DeformBounds>>,
    offset: Option<Arc<OffsetBounds>>,
    face_keys: BTreeMap<FaceId, String>,
    edge_keys: BTreeMap<EdgeId, String>,
    /// The checks of an admission that proved the body edge by edge.
    evidence: Option<Arc<NumericalEvidence>>,
    /// That admission, with its records. It holds a model of its own, so it
    /// is not handed between threads.
    #[transfer(skip)]
    admission: Option<Arc<Admission>>,
    /// The exact evaluation, where the body is exact. It is not handed between threads.
    #[transfer(skip)]
    checkpoint: Option<EvaluationCheckpoint>,
    /// The file the body was written to, or opened from unchanged, where one holds it.
    /// Its models are read from there, and none of its own is kept beside it.
    #[transfer(skip)]
    opened: Option<Arc<OpenedStep>>,
    /// The written file, where a step changed the body.
    #[transfer(skip)]
    step_file: Option<Arc<Vec<u8>>>,
    /// The origins of each face, by its name in the opened file.
    #[transfer(skip)]
    named: BTreeMap<String, Vec<Origin>>,
    #[transfer(skip)]
    touches: Vec<[f64; 3]>,
}

impl ModelBody {
    pub(crate) fn new(recipe: Arc<Recipe>, held: HeldModel) -> Self {
        Self {
            recipe,
            model: Some(held.model),
            body: Some(held.body),
            tolerance_mm: held.options.tolerance_mm,
            deformation: held.deformation,
            offset: held.offset,
            face_keys: held.face_keys,
            edge_keys: held.edge_keys,
            evidence: None,
            admission: None,
            checkpoint: None,
            opened: None,
            step_file: None,
            named: BTreeMap::new(),
            touches: Vec::new(),
        }
    }

    /// The exact result of a checkpoint.
    pub(crate) fn exact(recipe: Arc<Recipe>, checkpoint: EvaluationCheckpoint) -> Self {
        let built = checkpoint.built();
        Self {
            recipe,
            model: Some(built.model.clone()),
            body: Some(built.result),
            tolerance_mm: Rational::zero(),
            deformation: None,
            offset: None,
            face_keys: BTreeMap::new(),
            edge_keys: BTreeMap::new(),
            evidence: None,
            admission: None,
            checkpoint: Some(checkpoint),
            opened: None,
            step_file: None,
            named: BTreeMap::new(),
            touches: Vec::new(),
        }
    }

    /// A body with stored tolerances, as a file holds it: `named` are the origins of its
    /// faces by their names there, and `step_file` is what a step wrote.
    pub(crate) fn filed(
        recipe: Arc<Recipe>,
        tolerance_mm: Rational,
        opened: Arc<OpenedStep>,
        named: BTreeMap<String, Vec<Origin>>,
        touches: Vec<[f64; 3]>,
        step_file: Option<Arc<Vec<u8>>>,
    ) -> Self {
        Self {
            recipe,
            model: None,
            body: None,
            tolerance_mm,
            deformation: None,
            offset: None,
            face_keys: BTreeMap::new(),
            edge_keys: BTreeMap::new(),
            evidence: None,
            admission: None,
            checkpoint: None,
            opened: Some(opened),
            step_file,
            named,
            touches,
        }
    }

    /// The models of the body, whatever made it: its own, or one for each lump of the file
    /// that holds it, read from there the first time it is asked for.
    pub fn solids(&self, dec: &mut Decider) -> Result<Vec<(&Model, BodyId)>, Refusal> {
        if let (Some(model), Some(body)) = (&self.model, self.body) {
            return Ok(vec![(model, body)]);
        }
        let Some(opened) = &self.opened else {
            return Err(Refusal::new(
                "features.filed-body",
                "the body's file was not handed over with it",
            ));
        };
        (0..opened.bodies().len())
            .map(|index| {
                let solid = opened.solid(index, dec)?;
                Ok((&solid.model, solid.body))
            })
            .collect()
    }

    /// The exact evaluation, where the body is exact: later steps go on from it.
    pub fn checkpoint(&self) -> Option<&EvaluationCheckpoint> {
        self.checkpoint.as_ref()
    }

    /// The opened file that holds the body, one entry for each lump, where a file does.
    /// Display, measuring and export can read it as they read any import.
    pub fn opened(&self) -> Option<&Arc<OpenedStep>> {
        self.opened.as_ref()
    }

    /// The STEP file the body was written to. `None` where no step wrote one.
    pub fn step_bytes(&self) -> Option<&[u8]> {
        self.step_file.as_deref().map(Vec::as_slice)
    }

    /// Where the body touches itself, or two of its lumps touch, without a shared edge,
    /// such as two bores that meet along a line: one point for each contact of two faces.
    /// The wall or the gap has no thickness there, so a maker should be told.
    pub fn touches(&self) -> &[[f64; 3]] {
        &self.touches
    }

    /// The same body with the admission that proved it edge by edge.
    pub(crate) fn proved(self, admission: Admission) -> Self {
        Self {
            evidence: Some(Arc::new(admission.evidence().clone())),
            admission: Some(Arc::new(admission)),
            ..self
        }
    }

    /// The admission that proved the body edge by edge, where one did. A body
    /// that was handed between threads keeps only its checks
    /// ([`Self::evidence`]).
    pub fn admission(&self) -> Option<&Admission> {
        self.admission.as_deref()
    }

    /// The checks of the admission, where it proved the body edge by edge.
    pub fn evidence(&self) -> Option<&NumericalEvidence> {
        self.evidence.as_deref()
    }

    /// The key a maker gave a face.
    pub fn face_key(&self, face: FaceId) -> Option<&str> {
        self.face_keys.get(&face).map(String::as_str)
    }

    /// The origins of every face: by its name in [`Self::opened`] where a file holds the
    /// body, and by the key its maker gave it otherwise.
    pub fn face_origins(&self) -> BTreeMap<String, Vec<Origin>> {
        let Some(model) = &self.model else {
            return self.named.clone();
        };
        self.face_keys
            .iter()
            .map(|(face, key)| (key.clone(), model.face_origins(*face).to_vec()))
            .collect()
    }

    /// The recipe the body was built from.
    pub fn recipe(&self) -> &Recipe {
        &self.recipe
    }

    /// The model that holds the body. It may also hold the body as it was
    /// before a tolerance was stored. `None` where a file holds the body: ask
    /// [`Self::solids`].
    pub fn model(&self) -> Option<&Model> {
        self.model.as_ref()
    }

    /// The body in [`Self::model`].
    pub fn body(&self) -> Option<BodyId> {
        self.body
    }

    /// The tolerance the body states, in millimetres, zero for an exact one. No vertex
    /// or edge of it has a wider one.
    pub fn tolerance_mm(&self) -> &Rational {
        &self.tolerance_mm
    }

    /// What the refit proved, where the body is the result of a bend or a
    /// twist: for every face and edge, an upper bound on its distance from
    /// the exact warp of the source geometry.
    pub fn deform_bounds(&self) -> Option<&DeformBounds> {
        self.deformation.as_deref()
    }

    /// What the fit proved, where the body is a shell or an inward offset
    /// with fitted walls: for every fitted wall, an upper bound on its
    /// distance from the exact offset of its side at the same parameters.
    pub fn offset_bounds(&self) -> Option<&OffsetBounds> {
        self.offset.as_deref()
    }

    /// The bound [`Self::deform_bounds`] or [`Self::offset_bounds`] states for
    /// a face.
    pub fn face_bound(&self, face: FaceId) -> Option<&Rational> {
        let key = self.face_keys.get(&face)?;
        let warped = self
            .deform_bounds()
            .and_then(|bounds| bounds.faces.get(key));
        warped.or_else(|| self.offset_bounds()?.faces.get(key))
    }

    /// The bound [`Self::deform_bounds`] states for an edge.
    pub fn edge_bound(&self, edge: EdgeId) -> Option<&Rational> {
        self.deform_bounds()?.edges.get(self.edge_keys.get(&edge)?)
    }

    /// How many lumps, shells, faces, edges and vertices the body has in its model.
    /// `None` where a file holds it.
    pub fn counts(&self) -> Option<EntityCounts> {
        Some(self.model.as_ref()?.counts(self.body?))
    }

    /// The STEP file of the body, written as every solid within a tolerance is,
    /// and opened from the written bytes.
    pub fn publish(&self, dec: &mut Decider) -> Result<Published, Refusal> {
        let solid = match (&self.model, self.body, &self.opened) {
            (Some(model), Some(body), _) => {
                EditSolid::of_model_within(model, body, &self.tolerance_mm, dec)?
            }
            (_, _, Some(opened)) => {
                let step = StepId::new("part").expect("a step name");
                EditSolid::of_opened(opened, &step, None, dec)?
            }
            _ => {
                return Err(Refusal::new(
                    "features.filed-body",
                    "the body's file was not handed over with it",
                ));
            }
        };
        solid.publish(dec)
    }
}

/// A body of the model that a later step of the same recipe may read.
#[derive(Clone, Debug)]
pub(crate) struct HeldModel {
    pub(crate) model: Model,
    pub(crate) body: BodyId,
    /// Rule T1's floor in the frame the body was built in.
    pub(crate) floor_mm: Rational,
    /// What the body was admitted under.
    pub(crate) options: NumericalOptions,
    name: String,
    /// The keys a warp names its bounds by, for each entity of the body.
    vertex_keys: BTreeMap<VertexId, String>,
    edge_keys: BTreeMap<EdgeId, String>,
    face_keys: BTreeMap<FaceId, String>,
    /// Each use by its face, loop and place in the loop. A warp reads them.
    places: BTreeMap<(FaceId, usize, usize), Use>,
    /// What a warp proved, where it made the body.
    pub(crate) deformation: Option<Arc<DeformBounds>>,
    /// What the fit of its walls proved, where the body was hollowed or inset.
    pub(crate) offset: Option<Arc<OffsetBounds>>,
}

/// The two places a use starts and ends at, the way its loop goes, and its tag.
type Use = ([[Rational; 2]; 2], CopyTag);

/// The faces of each shell of each lump, by their place among a maker's faces.
pub(crate) type Lumps = Vec<Vec<Vec<usize>>>;

/// Every face of a definition in one shell of one lump.
pub(crate) fn one_shell(definition: &NumericalDefinition) -> Lumps {
    vec![vec![(0..definition.faces.len()).collect()]]
}

/// A maker's faces as a body of a new model, before anything is measured.
pub(crate) struct Built {
    model: Model,
    body: BodyId,
    vertices: Vec<VertexId>,
    edges: Vec<EdgeId>,
    faces: Vec<FaceId>,
}

/// Builds the body. Every use takes its copy from `native`, or else the straight
/// way between its two places; a plane needs none. `origins` names the faces by
/// their keys.
pub(crate) fn build(
    definition: &NumericalDefinition,
    native: &[NumericalNativeTrim],
    lumps: &Lumps,
    origins: &BTreeMap<String, Vec<Origin>>,
) -> Result<Built, Refusal> {
    let native: BTreeMap<_, _> = native
        .iter()
        .map(|trim| ((trim.face.as_str(), trim.boundary, trim.use_index), trim))
        .collect();
    let mut model = Model::new();
    let vertices: Vec<_> = definition
        .vertices
        .iter()
        .map(|vertex| {
            let [x, y, z] = vertex.position.clone();
            let point = model.geom_mut().add_point(PointDef::Explicit(Point3::new(
                x.into(),
                y.into(),
                z.into(),
            )));
            model.add_vertex(Vertex {
                point,
                tolerance: None,
            })
        })
        .collect();
    let edges: Vec<_> = definition
        .edges
        .iter()
        .map(|edge| {
            let curve = model.geom_mut().add_curve(edge.curve.clone());
            let [from, to] = edge.parameters.clone();
            let (sense, range) = if from < to {
                (Sense::Same, [from, to])
            } else {
                (Sense::Reversed, [to, from])
            };
            model.add_ranged_edge(
                Edge {
                    curve,
                    sense,
                    start: Some(vertices[edge.vertices[0]]),
                    end: Some(vertices[edge.vertices[1]]),
                    tolerance: None,
                },
                range,
            )
        })
        .collect();
    let mut faces = Vec::with_capacity(definition.faces.len());
    for face in &definition.faces {
        let surface = model.geom_mut().add_surface(face.surface.clone());
        let mut loops = Vec::with_capacity(face.loops.len());
        for (boundary, row) in face.loops.iter().enumerate() {
            let mut coedges = Vec::with_capacity(row.len());
            for (use_index, trim) in row.iter().enumerate() {
                let coedge = Coedge {
                    edge: edges[trim.edge],
                    sense: trim.sense,
                };
                let trace = match native.get(&(face.key.as_str(), boundary, use_index)) {
                    Some(own) => Some(Trace {
                        path: TracePath::Curve(own.curve.clone()),
                        tag: own.tag.clone(),
                    }),
                    None if matches!(face.surface, catallax_shapes::Surface::Plane(_)) => None,
                    None => {
                        // A use states its places the way its loop goes, and a
                        // trace from the low end of the edge's range.
                        let [from, to] = &definition.edges[trim.edge].parameters;
                        let [start, end] = trim.uv.clone();
                        let low_first = (trim.sense == Sense::Same) == (from < to);
                        let ends = if low_first {
                            [start, end]
                        } else {
                            [end, start]
                        };
                        Some(Trace {
                            path: TracePath::Straight(Arc::new(ends)),
                            tag: trim.tag.clone(),
                        })
                    }
                };
                coedges.push(match trace {
                    Some(trace) => model.add_traced_coedge(coedge, trace),
                    None => model.add_coedge(coedge),
                });
            }
            loops.push(model.add_loop(Loop::Coedges(coedges)));
        }
        faces.push(model.add_named_face(
            Face {
                surface,
                sense: face.sense,
                loops,
                tolerance: None,
            },
            origins.get(&face.key).cloned().unwrap_or_default(),
        ));
    }
    let lumps = lumps
        .iter()
        .map(|shells| {
            let shells = shells
                .iter()
                .map(|shell| {
                    let faces = shell.iter().map(|face| faces[*face]).collect();
                    model.add_shell(Shell { faces })
                })
                .collect();
            model.add_lump(Lump { shells })
        })
        .collect();
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps,
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    Ok(Built {
        model,
        body,
        vertices,
        edges,
        faces,
    })
}

/// How the last check of a body is made.
pub(crate) enum Apart {
    /// The maker has proved that no face runs into another.
    Proved,
    /// The faces are those of a sound solid bent or twisted by a map that is
    /// one to one over it, or a solid hollowed or inset by walls proved free
    /// of folds. The model's own check still looks for faces that
    /// cross.
    Carried,
}

impl Built {
    /// Gives the body its tolerances, under `options`.
    pub(crate) fn admit(
        mut self,
        definition: &NumericalDefinition,
        floor_mm: Rational,
        options: NumericalOptions,
        apart: Apart,
        dec: &mut Decider,
    ) -> Result<HeldModel, Refusal> {
        let cap = &options.tolerance_mm;
        let vertex_cap = options.vertex_tolerance_mm.as_ref().unwrap_or(cap);
        let measure = match apart {
            Apart::Proved => catallax_topology::numerical::measured_proved_body,
            Apart::Carried => catallax_topology::numerical::measured_carried_body,
        };
        let measured = measure(&mut self.model, self.body, cap, vertex_cap, dec)?;
        let vertex_keys = self
            .vertices
            .iter()
            .zip(&definition.vertices)
            .map(|(id, vertex)| (measured.vertices[id], vertex.key.clone()))
            .collect();
        let edge_keys = self
            .edges
            .iter()
            .zip(&definition.edges)
            .map(|(id, edge)| (measured.edges[id], edge.key.clone()))
            .collect();
        let face_keys = self
            .faces
            .iter()
            .zip(&definition.faces)
            .map(|(id, face)| (measured.faces[id], face.key.clone()))
            .collect();
        let mut places = BTreeMap::new();
        for (id, face) in self.faces.iter().zip(&definition.faces) {
            let id = measured.faces[id];
            for (boundary, row) in face.loops.iter().enumerate() {
                for (use_index, trim) in row.iter().enumerate() {
                    places.insert(
                        (id, boundary, use_index),
                        (trim.uv.clone(), trim.tag.clone()),
                    );
                }
            }
        }
        Ok(HeldModel {
            model: self.model,
            body: measured.body,
            floor_mm,
            options,
            name: definition.name.clone(),
            places,
            vertex_keys,
            edge_keys,
            face_keys,
            deformation: None,
            offset: None,
        })
    }
}

/// The body of a model that a maker embedded, as one body of the model within
/// `options`. `definition` names each face of `body` by its id.
pub(crate) fn hold(
    model: &Model,
    body: BodyId,
    definition: &NumericalDefinition,
    native: &[NumericalNativeTrim],
    origins: &BTreeMap<String, Vec<Origin>>,
    options: NumericalOptions,
    dec: &mut Decider,
) -> Result<HeldModel, Refusal> {
    let places: BTreeMap<&str, usize> = definition
        .faces
        .iter()
        .enumerate()
        .map(|(place, face)| (face.key.as_str(), place))
        .collect();
    let lumps = lumps_of(model, body, &|face| {
        places.get(format!("{face:?}").as_str()).copied()
    })?;
    let positions: Vec<_> = definition
        .vertices
        .iter()
        .map(|vertex| vertex.position.clone())
        .collect();
    let floor = BodyFrame::of_points(&positions).floor_mm();
    build(definition, native, &lumps, origins)?.admit(
        definition,
        floor,
        options,
        Apart::Carried,
        dec,
    )
}

impl HeldModel {
    /// A body that an admission already gave its tolerances, taken as the
    /// model holds it: nothing is measured again. `definition` is what it was
    /// admitted from, whose entities the model holds in its order, and
    /// `origins` names its faces by their keys there.
    pub(crate) fn adopted(
        (model, body): (&Model, BodyId),
        definition: &NumericalDefinition,
        floor_mm: Rational,
        options: NumericalOptions,
        origins: &BTreeMap<String, Vec<Origin>>,
    ) -> Self {
        let mut model = model.clone();
        let mut vertex_ids = model.vertices_of_body(body);
        let mut edge_ids = model.edges_of_body(body);
        let mut face_ids = model.faces_of_body(body);
        vertex_ids.sort_unstable();
        edge_ids.sort_unstable();
        face_ids.sort_unstable();
        let mut places = BTreeMap::new();
        for (id, face) in face_ids.iter().zip(&definition.faces) {
            model.set_face_origins(*id, origins.get(&face.key).cloned().unwrap_or_default());
            for (boundary, row) in face.loops.iter().enumerate() {
                for (use_index, trim) in row.iter().enumerate() {
                    places.insert(
                        (*id, boundary, use_index),
                        (trim.uv.clone(), trim.tag.clone()),
                    );
                }
            }
        }
        Self {
            vertex_keys: vertex_ids
                .into_iter()
                .zip(definition.vertices.iter().map(|vertex| vertex.key.clone()))
                .collect(),
            edge_keys: edge_ids
                .into_iter()
                .zip(definition.edges.iter().map(|edge| edge.key.clone()))
                .collect(),
            face_keys: face_ids
                .into_iter()
                .zip(definition.faces.iter().map(|face| face.key.clone()))
                .collect(),
            floor_mm,
            options,
            name: definition.name.clone(),
            places,
            deformation: None,
            offset: None,
            model,
            body,
        }
    }
}

/// The source a warp reads: the body as a definition, its copies, its shells
/// and the origins of its faces.
pub(crate) struct Source {
    pub(crate) definition: NumericalDefinition,
    pub(crate) native: Vec<NumericalNativeTrim>,
    pub(crate) lumps: Lumps,
    pub(crate) origins: BTreeMap<String, Vec<Origin>>,
}

/// The shells of a body, by the place of each face among a maker's faces.
pub(crate) fn lumps_of(
    model: &Model,
    body: BodyId,
    place: &dyn Fn(FaceId) -> Option<usize>,
) -> Result<Lumps, Refusal> {
    model
        .body(body)
        .lumps
        .iter()
        .map(|lump| {
            model
                .lump(*lump)
                .shells
                .iter()
                .map(|shell| {
                    let faces = model.shell(*shell).faces.iter();
                    faces
                        .map(|face| {
                            place(*face).ok_or_else(|| {
                                Refusal::new("deform.source", "a face of the source was not read")
                            })
                        })
                        .collect()
                })
                .collect()
        })
        .collect()
}

impl HeldModel {
    /// The body as the warp reads it, with the keys it was made with.
    pub(crate) fn source(&self) -> Result<Source, Refusal> {
        let model = &self.model;
        let missing = |what: &str| Refusal::new("deform.source", what.to_owned());
        let number = |value: &Real| {
            value
                .as_rational()
                .or_else(|| value.plain_rational())
                .ok_or_else(|| missing("a coordinate of the source is not a rational number"))
        };
        let mut vertex_ids = model.vertices_of_body(self.body);
        let mut edge_ids = model.edges_of_body(self.body);
        let mut face_ids = model.faces_of_body(self.body);
        // As the maker listed them.
        vertex_ids.sort_unstable();
        edge_ids.sort_unstable();
        face_ids.sort_unstable();
        let vertex_at: BTreeMap<_, _> = vertex_ids.iter().copied().zip(0..).collect();
        let edge_at: BTreeMap<_, _> = edge_ids.iter().copied().zip(0..).collect();
        let face_at: BTreeMap<_, usize> = face_ids.iter().copied().zip(0..).collect();
        let vertices = vertex_ids
            .iter()
            .map(|id| {
                let point = model.geom().position(model.vertex(*id).point);
                Ok(NumericalVertex {
                    key: self.vertex_keys[id].clone(),
                    position: [number(&point.x)?, number(&point.y)?, number(&point.z)?],
                })
            })
            .collect::<Result<Vec<_>, Refusal>>()?;
        let edges = edge_ids
            .iter()
            .map(|id| {
                let edge = model.edge(*id);
                let range = model
                    .edge_range(*id)
                    .ok_or_else(|| missing("an edge does not say which part of its curve it is"))?;
                let (Some(start), Some(end)) = (edge.start, edge.end) else {
                    return Err(missing("an edge has no end"));
                };
                let parameters = if edge.sense == Sense::Same {
                    range.clone()
                } else {
                    [range[1].clone(), range[0].clone()]
                };
                Ok(NumericalEdge {
                    key: self.edge_keys[id].clone(),
                    curve: model.geom().curve(edge.curve).clone(),
                    vertices: [vertex_at[&start], vertex_at[&end]],
                    parameters,
                })
            })
            .collect::<Result<Vec<_>, Refusal>>()?;
        let mut native = Vec::new();
        let mut faces = Vec::with_capacity(face_ids.len());
        let mut origins = BTreeMap::new();
        for face_id in face_ids {
            let face = model.face(face_id);
            let key = self.face_keys[&face_id].clone();
            origins.insert(key.clone(), model.face_origins(face_id).to_vec());
            let mut loops = Vec::with_capacity(face.loops.len());
            for (boundary, loop_id) in face.loops.iter().enumerate() {
                let Loop::Coedges(coedges) = model.loop_(*loop_id) else {
                    return Err(missing("a face has a point boundary"));
                };
                let mut row = Vec::with_capacity(coedges.len());
                for (use_index, coedge_id) in coedges.iter().enumerate() {
                    let coedge = model.coedge(*coedge_id);
                    let edge = &edges[edge_at[&coedge.edge]];
                    let (uv, stated) = self
                        .places
                        .get(&(face_id, boundary, use_index))
                        .ok_or_else(|| missing("a use of the source has no places"))?;
                    let trace = model.trace(*coedge_id);
                    let tag = trace.map_or(stated, |trace| &trace.tag).clone();
                    if let Some(TracePath::Curve(curve)) = trace.map(|trace| &trace.path) {
                        native.push(NumericalNativeTrim {
                            face: key.clone(),
                            boundary,
                            use_index,
                            edge: edge.key.clone(),
                            curve: curve.clone(),
                            tag: tag.clone(),
                        });
                    }
                    row.push(NumericalTrim {
                        edge: edge_at[&coedge.edge],
                        sense: coedge.sense,
                        uv: uv.clone(),
                        tag,
                    });
                }
                loops.push(row);
            }
            faces.push(NumericalFace {
                key,
                surface: model.geom().surface(face.surface).clone(),
                sense: face.sense,
                loops,
            });
        }
        let lumps = lumps_of(model, self.body, &|face| face_at.get(&face).copied())?;
        Ok(Source {
            definition: NumericalDefinition {
                name: self.name.clone(),
                vertices,
                edges,
                faces,
            },
            native,
            lumps,
            origins,
        })
    }
}
