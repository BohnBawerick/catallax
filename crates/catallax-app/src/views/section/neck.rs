//! A plane between two complete rims cuts a cylindrical wall in a whole
//! circle. This avoids intersecting the extensions of remote fitted edges.
use super::*;
use crate::queries::separation::{axis_index, edge_box, outer_box};
use catallax_measure::BoundingBox;
use catallax_numbers::{Fact, FactKind, FactOrigin};
use catallax_shapes::{Circle, Curve, GeomKey};
use catallax_topology::{BodyKind, Coedge, Edge, Face, LoopId, Lump, Shell};

fn ring(model: &mut Model, edge: EdgeId, sense: Sense) -> LoopId {
    let coedge = model.add_coedge(Coedge { edge, sense });
    model.add_loop(Loop::Coedges(vec![coedge]))
}

/// Only a disk or one concentric annulus, on one shell. Every old trim
/// must be strictly on one side and every crossed wall must be axial.
pub(super) fn cut(
    model: &Model,
    body: BodyId,
    plane: &SectionPlane,
    dec: &mut Decider,
) -> Option<SectionSolid> {
    let input = model.body(body);
    if input.kind != BodyKind::Solid
        || input.lumps.len() != 1
        || model.lump(input.lumps[0]).shells.len() != 1
        || model.tolerant_entity(body).is_some()
    {
        return None;
    }
    let normal = plane.normal.to_real();
    let axis = axis_index(&normal)?;
    let z = [&plane.origin.x, &plane.origin.y, &plane.origin.z][axis];
    let positive = [&plane.normal.x, &plane.normal.y, &plane.normal.z][axis] > &Rational::zero();
    let retained = |b: &BoundingBox| {
        if &b.max[axis] < z {
            Some(positive)
        } else if &b.min[axis] > z {
            Some(!positive)
        } else {
            None
        }
    };
    let mut sources = BTreeMap::new();
    let mut walls = Vec::new();
    for id in model.faces_of_body(body) {
        let face = model.face(id);
        if let Some(keep) = retained(&outer_box(model, id, dec)?) {
            if keep {
                sources.insert(id, vec![SectionSource::Original(id)]);
            }
            continue;
        }
        let Surface::Cylinder(cylinder) = model.geom().surface(face.surface) else {
            return None;
        };
        if axis_index(&cylinder.axis)? != axis {
            return None;
        }
        let mut loops = Vec::new();
        for &lp in &face.loops {
            let Loop::Coedges(cs) = model.loop_(lp) else {
                return None;
            };
            let mut side = None;
            for &coedge in cs {
                let keep = retained(&edge_box(model, model.coedge(coedge).edge, dec)?)?;
                if side.replace(keep).is_some_and(|s| s != keep) {
                    return None;
                }
            }
            if side? {
                loops.push(lp);
            }
        }
        // The connected face reaches both half-spaces, and no trim meets
        // the plane. Membership is constant around the complete circle.
        if loops.is_empty() || loops.len() == face.loops.len() {
            return None;
        }
        let mut center = cylinder.origin.clone();
        *[&mut center.x, &mut center.y, &mut center.z][axis] = z.clone().into();
        walls.push((id, loops, center, cylinder.radius_sq.clone()));
    }
    walls.sort_by_key(|w| model.face(w.0).sense);
    match walls.as_slice() {
        [(outer, ..)] if model.face(*outer).sense == Sense::Same => {}
        [(outer, _, a, r), (inner, _, b, s)]
            if model.face(*outer).sense == Sense::Same
                && model.face(*inner).sense == Sense::Reversed
                && sign(&a.minus(b).norm_squared(), dec).ok()? == 0
                && sign(&(r - s), dec).ok()? > 0 => {}
        _ => return None,
    }
    let mut result = model.clone();
    let reference = perpendicular(&normal, dec).ok()?;
    let surface = result.geom_mut().add_surface(Surface::Plane(Plane {
        origin: plane.origin.to_real(),
        normal: normal.clone(),
        ref_dir: reference.clone(),
    }));
    let mut rims = Vec::new();
    let mut cap_edges = Vec::new();
    for (id, kept, center, radius_sq) in walls {
        let mut wall = model.face(id).clone();
        let curve = result.geom_mut().add_curve(Curve::Circle(Circle {
            center,
            normal: normal.clone(),
            radius_sq,
            ref_dir: reference.clone(),
        }));
        for support in [surface, wall.surface] {
            result.geom_mut().record_fact(Fact {
                kind: FactKind::Incident,
                a: GeomKey::Curve(curve),
                b: GeomKey::Surface(support),
                at: None,
                origin: FactOrigin::Construction("axial plane section"),
            });
        }
        let edge = result.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: None,
            end: None,
            tolerance: None,
        });
        cap_edges.push(edge);
        rims.push(ring(&mut result, edge, wall.sense));
        wall.loops.clear();
        for lp in kept {
            let Loop::Coedges(cs) = model.loop_(lp) else {
                return None;
            };
            let copies = cs
                .iter()
                .map(|&c| result.add_coedge(model.coedge(c).clone()))
                .collect();
            wall.loops.push(result.add_loop(Loop::Coedges(copies)));
        }
        let opposite = if wall.sense == Sense::Same {
            Sense::Reversed
        } else {
            Sense::Same
        };
        wall.loops.push(ring(&mut result, edge, opposite));
        let clipped = result.add_named_face(wall, model.face_origins(id).to_vec());
        sources.insert(clipped, vec![SectionSource::Original(id)]);
    }
    let cap = result.add_face(Face {
        surface,
        sense: Sense::Same,
        loops: rims,
        tolerance: None,
    });
    sources.insert(cap, vec![SectionSource::Cap(cap)]);
    let shell = result.add_shell(Shell {
        faces: sources.keys().copied().collect(),
    });
    let lump = result.add_lump(Lump {
        shells: vec![shell],
    });
    let mut clipped = input.clone();
    clipped.lumps = vec![lump];
    let body = result.add_body(clipped);
    if !result.check(body).is_empty() {
        return None;
    }
    let edge_sources = result
        .edges_of_body(body)
        .into_iter()
        .map(|e| {
            let source = if cap_edges.contains(&e) {
                SectionSource::Cap(cap)
            } else {
                SectionSource::Original(e)
            };
            (e, vec![source])
        })
        .collect();
    Some(SectionSolid {
        model: result,
        body,
        face_sources: sources,
        edge_sources,
    })
}
