//! Extruded spline walls written as rational patches, for a Boolean whose
//! other operand meets one across its generators.
//!
//! A wall's own form answers a surface that runs along its generators, or a
//! plane square to them, by its profile alone. Any other surface cuts it in a
//! curve of both parameters, which only the patch search finds. The patch has
//! the same points at the same parameters, so changing the form changes no
//! geometry. A wall that no such curve bounds afterwards gets its own form
//! back, which later steps read more cheaply.

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::{Curve, RationalPatch, SplineSupport, Surface, SurfaceId};
use catallax_topology::{BodyId, EdgeId, FaceId, Loop, Model, substituted_body};
use std::collections::BTreeMap;

/// The operands with their walls as patches.
pub(crate) struct Patched {
    pub bodies: [BodyId; 2],
    /// Each patch's wall.
    walls: BTreeMap<SurfaceId, SurfaceId>,
    /// Each copied face and edge, with its source.
    pub faces: BTreeMap<FaceId, FaceId>,
    pub edges: BTreeMap<EdgeId, EdgeId>,
}

/// Whether the refusal says that a wall's own form has no answer for a surface.
pub(crate) fn asks_for_patches(refusal: &Refusal) -> bool {
    matches!(
        refusal.code,
        "intersect.unsupported-pair" | "intersect.bezier-plane-oblique"
    )
}

/// The refusal of a Boolean that has no answer on the patches either: the first
/// code, which callers know, with both reasons. A request that is itself over
/// its time or its allowance stands as that.
pub(crate) fn neither(mut first: Refusal, second: Refusal) -> Refusal {
    if second.code == "numbers.deadline" || catallax_numbers::current_operation_work().exhausted {
        return second;
    }
    first.detail = format!(
        "{}; with the wall as a patch, {}: {}",
        first.detail, second.code, second.detail
    );
    first
}

/// Both bodies with every extruded spline wall as a patch. `None` where
/// neither has such a wall.
pub(crate) fn patched(
    model: &mut Model,
    bodies: [BodyId; 2],
    dec: &mut Decider,
) -> Result<Option<Patched>, Refusal> {
    // A face made on a wall, such as the start of an extrusion from it, already
    // has the wall's patch. Its section curves know that patch by identity.
    let mut known: Vec<(SurfaceId, RationalPatch)> = Vec::new();
    let mut walls = Vec::new();
    for body in bodies {
        for face in model.faces_of_body(body) {
            let id = model.face(face).surface;
            match model.geom().surface(id) {
                Surface::BSpline(SplineSupport::RationalPatch(patch))
                    if known.iter().all(|(other, _)| *other != id) =>
                {
                    known.push((id, patch.clone()));
                }
                Surface::BSpline(SplineSupport::BezierExtrusion(wall))
                    if walls.iter().all(|(other, _)| *other != id) =>
                {
                    walls.push((id, wall.clone()));
                }
                _ => {}
            }
        }
    }
    if walls.is_empty() {
        return Ok(None);
    }
    let mut forms = BTreeMap::new();
    for (id, wall) in walls {
        let same = known
            .iter()
            .find(|(_, patch)| patch.carrier().same_definition(wall.carrier()));
        let form = if let Some((patch, _)) = same {
            *patch
        } else {
            let patch = RationalPatch::new(wall.carrier().clone(), dec)?;
            let form =
                model
                    .geom_mut()
                    .add_surface(Surface::BSpline(SplineSupport::RationalPatch(
                        patch.clone(),
                    )));
            known.push((form, patch));
            form
        };
        forms.insert(id, form);
    }
    let mut result = Patched {
        bodies,
        walls: forms.iter().map(|(wall, form)| (*form, *wall)).collect(),
        faces: BTreeMap::new(),
        edges: BTreeMap::new(),
    };
    for body in &mut result.bodies {
        let source = *body;
        if !model
            .faces_of_body(source)
            .iter()
            .any(|face| forms.contains_key(&model.face(*face).surface))
        {
            continue;
        }
        let copy = substituted_body(
            model,
            source,
            forms.clone(),
            BTreeMap::new(),
            BTreeMap::new(),
        );
        // A copy keeps the order of its source.
        let (new, old) = (model.faces_of_body(copy), model.faces_of_body(source));
        result.faces.extend(new.into_iter().zip(old));
        let (new, old) = (model.edges_of_body(copy), model.edges_of_body(source));
        result.edges.extend(new.into_iter().zip(old));
        *body = copy;
    }
    Ok(Some(result))
}

impl Patched {
    /// The walls of `body` that keep only sides of their own, in their own
    /// form again. The copy keeps the order of its faces and edges. `None` where
    /// every wall needs its patch.
    pub(crate) fn restored(&self, model: &mut Model, body: BodyId) -> Option<BodyId> {
        let mut own = self.walls.clone();
        for face in model.faces_of_body(body) {
            let face = model.face(face);
            let cut = own.contains_key(&face.surface)
                && face.loops.iter().any(|lp| {
                    let Loop::Coedges(coedges) = model.loop_(*lp) else {
                        return false;
                    };
                    coedges.iter().any(|coedge| {
                        let curve = model.edge(model.coedge(*coedge).edge).curve;
                        matches!(
                            model.geom().curve(curve),
                            Curve::PatchSection(_) | Curve::PatchPair(_)
                        )
                    })
                });
            if cut {
                own.remove(&face.surface);
            }
        }
        let used = model
            .faces_of_body(body)
            .iter()
            .any(|face| own.contains_key(&model.face(*face).surface));
        used.then(|| substituted_body(model, body, own, BTreeMap::new(), BTreeMap::new()))
    }
}
