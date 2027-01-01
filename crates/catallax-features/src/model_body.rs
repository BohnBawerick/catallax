//! Fitted bodies held as one body of the model: how a maker's faces become
//! one, what the recipe answers with, and what a later warp reads back.

use crate::deform::DeformBounds;
use crate::{EvaluationCheckpoint, OffsetBounds};
use catallax_import::tolerant::edit::{EditSolid, Published};
use catallax_import::tolerant::opened::OpenedStep;
use catallax_numbers::{Decider, Rational, Refusal};
use catallax_recipe::{Origin, Recipe, StepId};
use catallax_topology::numerical::NumericalOptions;
use catallax_topology::numerical::tolerance::BodyFrame;
use catallax_topology::{BodyEdit, BodyId, BodyKind, EdgeId, EntityCounts, FaceId, Model, Shells};
use std::collections::{BTreeMap, BTreeSet};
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

    /// The key a maker gave a face.
    pub fn face_key(&self, face: FaceId) -> Option<&str> {
        self.model.as_ref()?.face_key(face)
    }

    /// The origins of every face: by its name in [`Self::opened`] where a file holds the
    /// body, and by the key its maker gave it otherwise.
    pub fn face_origins(&self) -> BTreeMap<String, Vec<Origin>> {
        let (Some(model), Some(body)) = (&self.model, self.body) else {
            return self.named.clone();
        };
        let faces = model.faces_of_body(body).into_iter();
        faces
            .filter_map(|face| {
                let key = model.face_key(face)?.to_owned();
                Some((key, model.face_origins(face).to_vec()))
            })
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
        let key = self.face_key(face)?;
        let warped = self
            .deform_bounds()
            .and_then(|bounds| bounds.faces.get(key));
        warped.or_else(|| self.offset_bounds()?.faces.get(key))
    }

    /// The bound [`Self::deform_bounds`] states for an edge.
    pub fn edge_bound(&self, edge: EdgeId) -> Option<&Rational> {
        let key = self.model.as_ref()?.edge_key(edge)?;
        self.deform_bounds()?.edges.get(key)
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
    /// What a warp proved, where it made the body.
    pub(crate) deformation: Option<Arc<DeformBounds>>,
    /// What the fit of its walls proved, where the body was hollowed or inset.
    pub(crate) offset: Option<Arc<OffsetBounds>>,
}

/// How the last check of a body is made.
pub(crate) enum Apart {
    /// Nothing is known.
    Unknown,
    /// The maker has proved that no face runs into another.
    Proved,
    /// The faces are those of a sound solid bent or twisted by a map that is
    /// one to one over it, or a solid hollowed or inset by walls proved free
    /// of folds. The model's own check still looks for faces that
    /// cross.
    Carried,
}

/// Rule T1's floor in the frame of the vertices that a body's faces use.
pub(crate) fn floor_mm(edit: &BodyEdit) -> Result<Rational, Refusal> {
    let mut used = BTreeSet::new();
    for face in 0..edit.faces().len() {
        for own in edit.uses(face)?.iter().flatten() {
            used.extend(edit.edge_ends(own.edge));
        }
    }
    let places = used.into_iter().map(|vertex| edit.position(vertex));
    let places = places.collect::<Result<Vec<_>, Refusal>>()?;
    Ok(BodyFrame::of_points(&places).floor_mm())
}

/// Adds the solid that a maker has laid out and gives it its tolerances, under
/// `options` and not below `floor_mm`.
pub(crate) fn admit(
    edit: BodyEdit,
    shells: &Shells,
    floor_mm: Rational,
    options: NumericalOptions,
    apart: Apart,
    dec: &mut Decider,
) -> Result<HeldModel, Refusal> {
    let (mut model, body) = edit.finish(BodyKind::Solid, shells)?;
    let cap = &options.tolerance_mm;
    let vertex_cap = options.vertex_tolerance_mm.as_ref().unwrap_or(cap);
    let measure = match apart {
        Apart::Unknown => catallax_topology::numerical::measured_body,
        Apart::Proved => catallax_topology::numerical::measured_proved_body,
        Apart::Carried => catallax_topology::numerical::measured_carried_body,
    };
    let body = measure(&mut model, body, cap, vertex_cap, dec)?.body;
    Ok(HeldModel {
        model,
        body,
        floor_mm,
        options,
        deformation: None,
        offset: None,
    })
}
