//! Extruded spline walls written as rational patches, for a Boolean whose
//! other operand meets one across its generators.
//!
//! A wall's own form answers a surface that runs along its generators, or a
//! plane square to them, by its profile alone. Any other surface cuts it in a
//! curve of both parameters, which only the patch search finds. The patch has
//! the same points at the same parameters, so changing the form changes no
//! geometry. A wall whose every edge afterwards runs along it or square to it
//! gets its own form back, which later steps read more cheaply and a file can
//! state. That is decided for each Boolean, so a wall that loses its last such
//! curve in a later one is an extruded wall again.

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::{
    BezierExtrusion, Curve, CurveId, RationalPatch, SplineSupport, Surface, SurfaceId,
};
use catallax_topology::{BodyId, EdgeId, FaceId, Loop, Model, substituted_body};
use std::collections::BTreeMap;

/// Surfaces written as patches, each with its wall where that is known.
pub(crate) type Walls = BTreeMap<SurfaceId, Option<SurfaceId>>;

/// The operands with their walls as patches.
pub(crate) struct Patched {
    pub bodies: [BodyId; 2],
    /// Each patch's wall.
    pub walls: Walls,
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
/// code, which callers know, with both reasons. Where the patches have an answer
/// but the time or the allowance ran out before it, that is the reason.
pub(crate) fn neither(mut first: Refusal, mut second: Refusal) -> Refusal {
    if matches!(second.code, "numbers.deadline" | "numbers.operation-budget")
        || catallax_numbers::current_operation_work().exhausted
    {
        second.detail = format!("{}, with the wall as a patch", second.detail);
        return second;
    }
    first.detail = format!(
        "{}; with the wall as a patch, {}",
        first.detail, second.detail
    );
    first.with_cause(second)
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
        walls: forms
            .iter()
            .map(|(wall, form)| (*form, Some(*wall)))
            .collect(),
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

/// The patches of both bodies that a cut or a hole trims.
pub(crate) fn trimmed(model: &Model, bodies: [BodyId; 2]) -> Walls {
    bodies
        .into_iter()
        .flat_map(|body| model.faces_of_body(body))
        .filter(|face| {
            let face = model.face(*face);
            matches!(
                model.geom().surface(face.surface),
                Surface::BSpline(SplineSupport::RationalPatch(_))
            ) && match face.loops.as_slice() {
                [only] => match model.loop_(*only) {
                    Loop::Coedges(coedges) => {
                        coedges.len() != 4
                            || coedges.iter().any(|coedge| {
                                let curve = model.edge(model.coedge(*coedge).edge).curve;
                                matches!(
                                    model.geom().curve(curve),
                                    Curve::PatchSection(_) | Curve::PatchPair(_)
                                )
                            })
                    }
                    Loop::Vertex(_) => false,
                },
                _ => true,
            }
        })
        .map(|face| (model.face(face).surface, None))
        .collect()
}

/// Writes each section edge of a patch face by its places on that very patch.
/// Where two walls of one curve met, as in a part and its mirror image, an edge
/// can come from the one and bound a face of the other. Every later reader looks
/// for it on the face's own patch.
fn settle(
    model: &mut Model,
    faces: &[FaceId],
    own: &BTreeMap<SurfaceId, SurfaceId>,
    curves: &mut BTreeMap<CurveId, CurveId>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    for face in faces {
        let face = model.face(*face).clone();
        let Surface::BSpline(SplineSupport::RationalPatch(patch)) =
            model.geom().surface(face.surface)
        else {
            continue;
        };
        if own.contains_key(&face.surface) {
            continue;
        }
        let patch = patch.clone();
        for lp in &face.loops {
            let Loop::Coedges(coedges) = model.loop_(*lp).clone() else {
                continue;
            };
            for coedge in coedges {
                let curve = model.edge(model.coedge(coedge).edge).curve;
                if curves.contains_key(&curve) {
                    continue;
                }
                let Curve::PatchSection(branch) = model.geom().curve(curve) else {
                    continue;
                };
                let branch = branch.clone();
                if let Some(here) = catallax_intersect::section_on_patch(&patch, &branch, dec)? {
                    let here = model.geom_mut().add_curve(Curve::PatchSection(here));
                    curves.insert(curve, here);
                }
            }
        }
    }
    Ok(())
}

/// `body` with each of the `patches` that keeps only sides of its own as an
/// extruded wall again. The copy keeps the order of its faces and edges.
/// `None` where nothing changes.
pub(crate) fn restored(
    model: &mut Model,
    body: BodyId,
    patches: &Walls,
    dec: &mut Decider,
) -> Result<Option<BodyId>, Refusal> {
    let faces = model.faces_of_body(body);
    let mut own = BTreeMap::new();
    let mut curves = BTreeMap::new();
    'patches: for (surface, known) in patches {
        let Surface::BSpline(SplineSupport::RationalPatch(patch)) = model.geom().surface(*surface)
        else {
            continue;
        };
        let mut used = false;
        let mut wall = None;
        let mut lines = BTreeMap::new();
        for face in &faces {
            let face = model.face(*face);
            if face.surface != *surface {
                continue;
            }
            used = true;
            if wall.is_none() {
                let Some(found) = BezierExtrusion::of_patch(patch, dec)? else {
                    continue 'patches;
                };
                wall = Some(found);
            }
            let Some(wall) = &wall else { continue };
            for lp in &face.loops {
                let Loop::Coedges(coedges) = model.loop_(*lp) else {
                    continue 'patches;
                };
                for coedge in coedges {
                    let curve = model.edge(model.coedge(*coedge).edge).curve;
                    let written = model.geom().curve(curve);
                    let Some(side) = wall.own_side(written, dec)? else {
                        continue 'patches;
                    };
                    if !side.same_definition(written) {
                        lines.insert(curve, side);
                    }
                }
            }
        }
        if let (true, Some(wall)) = (used, wall) {
            let wall = known.unwrap_or_else(|| {
                let support = SplineSupport::BezierExtrusion(wall);
                model.geom_mut().add_surface(Surface::BSpline(support))
            });
            own.insert(*surface, wall);
            for (curve, line) in lines {
                curves
                    .entry(curve)
                    .or_insert_with(|| model.geom_mut().add_curve(line));
            }
        }
    }
    settle(model, &faces, &own, &mut curves, dec)?;
    Ok((!own.is_empty() || !curves.is_empty())
        .then(|| substituted_body(model, body, own, curves, BTreeMap::new())))
}
