//! Proof that a solid's hollows lie in its material, apart from each other.
//!
//! The face-pair check already keeps every shell from crossing another. So one
//! point of a hollow's shell decides where the whole shell lies: inside the
//! outer shell and outside every other hollow.

use std::time::Instant;

use catallax_boolean::{Containment, classify_point};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, MarkLog, Outcome, Sign};
use catallax_shapes::{Point3, Surface as GeomSurface};
use catallax_topology::{BodyId, Loop, Model};

use super::{BuildRefusal, build_solid_exact, not_solid};
use crate::{Face, ImportRefusal, Solid};

struct Part {
    model: Model,
    body: BodyId,
}

/// Refuses a solid with a hollow that is inside out, outside the solid or
/// inside another hollow, and one where this is not decided.
pub(super) fn check(solid: &Solid, deadline: Option<Instant>) -> Result<(), BuildRefusal> {
    let mut dec = Decider::default();
    dec.set_deadline(crate::request::or_import(deadline));
    let mut parts = Vec::new();
    for (index, shell) in solid.shells().enumerate() {
        // A hollow's faces look out of the material, so turned over they bound
        // the hollow itself.
        let mut faces = shell.to_vec();
        if index > 0 {
            faces.iter_mut().for_each(Face::reverse);
        }
        let part = Solid {
            name: solid.name.clone(),
            faces,
            voids: Vec::new(),
            unsure: None,
        };
        let mut model = Model::new();
        let body = build_solid_exact(&mut model, &part, None, &MarkLog::new(), deadline, true)?;
        let filled = volume(&model, body, &Accuracy::default(), &mut dec)
            .is_ok_and(|measured| measured.value.lo.sign() == Sign::Positive);
        if !filled {
            return Err(refused(solid, "one of its shells is inside out or empty"));
        }
        parts.push(Part { model, body });
    }
    for hollow in 1..parts.len() {
        let point = surface_point(&parts[hollow])
            .ok_or_else(|| refused(solid, "a hollow has no point to place it by"))?;
        for (other, part) in parts.iter_mut().enumerate() {
            if other == hollow {
                continue;
            }
            let placed = classify_point(&mut part.model, part.body, &point, &mut dec);
            let right = match (other, placed) {
                (0, Outcome::Proven(Containment::Inside)) => true,
                (0, _) => false,
                (_, Outcome::Proven(Containment::Outside)) => true,
                _ => false,
            };
            if !right {
                return Err(refused(
                    solid,
                    "a hollow is not proved to lie in the material, clear of the others",
                ));
            }
        }
    }
    Ok(())
}

fn refused(solid: &Solid, why: &str) -> BuildRefusal {
    if catallax_numbers::current_operation_work().exhausted {
        return ImportRefusal::ResourceLimit.into();
    }
    not_solid(format!("{}: {why}", solid.name)).into()
}

/// A point of a shell: a vertex, a point of a ring edge, or a point of a whole
/// sphere or ring face.
fn surface_point(part: &Part) -> Option<Point3> {
    let model = &part.model;
    let lump = model.lump(*model.body(part.body).lumps.first()?);
    let face = model.face(*model.shell(*lump.shells.first()?).faces.first()?);
    if let Some(boundary) = face.loops.first() {
        match model.loop_(*boundary) {
            Loop::Vertex(vertex) => {
                return Some(model.geom().position(model.vertex(*vertex).point));
            }
            Loop::Coedges(coedges) => {
                let edge = model.edge(model.coedge(*coedges.first()?).edge);
                return Some(match edge.start {
                    Some(vertex) => model.geom().position(model.vertex(vertex).point),
                    None => model
                        .geom()
                        .curve(edge.curve)
                        .parameter_origin(model.geom()),
                });
            }
        }
    }
    let (center, direction, reach) = match model.geom().surface(face.surface) {
        GeomSurface::Sphere(s) => (&s.center, &s.ref_dir, s.radius.clone()),
        GeomSurface::Torus(t) => (&t.center, &t.ref_dir, &t.major + &t.minor),
        _ => return None,
    };
    let length = direction.norm_squared().sqrt();
    Some(center.plus(&direction.scaled(&(&reach / &length))))
}
