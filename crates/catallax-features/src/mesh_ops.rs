//! Mesh Booleans and decimation as recipe steps, RECIPE.md sections 4.21 and
//! 4.22.
//!
//! A mesh step keeps its exact triangles beside its B-rep body, so the next
//! mesh step reads triangles, not faces. Each result's B-rep is built as an
//! imported mesh's is (section 4.19): coplanar neighbours from the same face of
//! the import join one planar face.

use std::collections::HashMap;
use std::sync::Arc;

use catallax_import::mesh::{ClosedMesh, boolean, decimate};
use catallax_numbers::{Decider, Rational, Refusal};
use catallax_recipe::{BooleanKind, Origin};
use catallax_shapes::Isometry;
use catallax_topology::{BodyId, Model};

use crate::mesh_import::FaceNames;

/// The exact triangles of a mesh step.
#[derive(Clone, Debug)]
pub(crate) struct MeshValue {
    /// The triangles in their own frame.
    mesh: Arc<ClosedMesh>,
    /// How they sit in the model; `None` when they are in model coordinates.
    placement: Option<Isometry>,
    names: FaceNames,
}

impl MeshValue {
    /// An imported mesh as read, before its placement.
    pub(crate) fn imported(mesh: ClosedMesh, placement: Isometry, names: FaceNames) -> Self {
        Self {
            mesh: Arc::new(mesh),
            placement: Some(placement),
            names,
        }
    }

    /// The triangles in model coordinates.
    fn placed(&self, dec: &mut Decider) -> Result<Arc<ClosedMesh>, Refusal> {
        let Some(placement) = &self.placement else {
            return Ok(Arc::clone(&self.mesh));
        };
        let motion = placement
            .rational_matrix()
            .zip(placement.translation.rational_components());
        let Some((rotation, translation)) = motion else {
            return Err(Refusal::new(
                "import.mesh-pose",
                "a mesh pose must be an exact rational motion",
            ));
        };
        Ok(Arc::new(self.mesh.placed(rotation, translation, dec)?))
    }

    /// The result value and its B-rep body with its bounding radius.
    fn build(
        model: &mut Model,
        mesh: ClosedMesh,
        names: FaceNames,
        dec: &mut Decider,
    ) -> Result<(BodyId, Rational, Self), Refusal> {
        let (body, radius, names) = crate::mesh_import::build_named(model, &mesh, names, dec)?;
        let value = Self {
            mesh: Arc::new(mesh),
            placement: None,
            names,
        };
        Ok((body, radius, value))
    }
}

/// `mesh_boolean`: the exact Boolean of two mesh steps.
pub(crate) fn boolean(
    model: &mut Model,
    kind: &BooleanKind,
    target: &MeshValue,
    tool: &MeshValue,
    dec: &mut Decider,
) -> Result<(BodyId, Rational, MeshValue), Refusal> {
    let (a, b) = (target.placed(dec)?, tool.placed(dec)?);
    let kind = match kind {
        BooleanKind::Union => boolean::Kind::Union,
        BooleanKind::Subtract => boolean::Kind::Subtract,
        BooleanKind::Intersect => boolean::Kind::Intersect,
    };
    let outcome = boolean::boolean(&a, &b, kind, dec)?;
    // One origin list for both operands, each origin once, in operand order.
    let mut origins: Vec<Origin> = Vec::new();
    let mut known: HashMap<&Origin, u32> = HashMap::new();
    let maps: [Vec<u32>; 2] = [target, tool].map(|value| {
        let slots = value.names.origins.iter().map(|origin| {
            *known.entry(origin).or_insert_with(|| {
                origins.push(origin.clone());
                origins.len() as u32 - 1
            })
        });
        slots.collect()
    });
    let names = |side: u8| {
        if side == 0 {
            &target.names
        } else {
            &tool.names
        }
    };
    let labels = outcome
        .sources
        .iter()
        .map(|&(side, t)| maps[side as usize][names(side).labels[t as usize] as usize]);
    let numbers = outcome
        .sources
        .iter()
        .map(|&(side, t)| names(side).numbers[t as usize]);
    let names = FaceNames {
        origins: origins.into(),
        labels: labels.collect(),
        numbers: numbers.collect(),
    };
    MeshValue::build(model, outcome.mesh, names, dec)
}

/// `mesh_decimate`: the mesh step with edges collapsed towards `triangles`.
pub(crate) fn decimate(
    model: &mut Model,
    input: &MeshValue,
    triangles: u32,
    dec: &mut Decider,
) -> Result<(BodyId, Rational, MeshValue), Refusal> {
    let placed = input.placed(dec)?;
    let outcome = decimate::decimate(&placed, triangles as usize, dec)?;
    let kept = |of: &[u32]| outcome.sources.iter().map(|&t| of[t as usize]).collect();
    let names = FaceNames {
        origins: Arc::clone(&input.names.origins),
        labels: kept(&input.names.labels),
        numbers: kept(&input.names.numbers),
    };
    MeshValue::build(model, outcome.mesh, names, dec)
}
