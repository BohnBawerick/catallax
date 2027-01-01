//! The part of a solid on one side of a plane or of an open sheet.
//!
//! A half space is a body like any other as far as the solid reaches: a block
//! that stands on the plane and holds all of the solid on its side. So the part
//! above the plane is what the solid shares with that block, the part below is
//! the solid without it, and a face of the solid that lies in the plane is
//! settled as any two faces in one surface are.
//!
//! A sheet has no inside, and to close it would need faces that nobody asked for.
//! So the two bodies are cut along each other and the pieces told apart by what
//! bounds them ([`super::boolean::halves`]). Each half is judged as the solid
//! without the other, which holds the two to make up the whole and share nothing.

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{FaceRef, Origin};
use catallax_topology::{BodyId, Model};

use std::sync::Arc;

use super::boolean::{Kind, halves};
use super::geom::{Bounds, Frame, V, along, dot, sub};
use super::level::chosen;
use super::solid::{Read, Solid, refuse};
use super::start::prism;
use super::{EditSolid, gate, taken};

/// Faces that need not close, to part a solid with. Their normals point to its
/// front.
#[derive(Clone, Debug)]
pub struct EditSheet {
    solid: Solid,
}

impl EditSheet {
    pub(super) fn solid(&self) -> &Solid {
        &self.solid
    }

    /// The faces of a solid as a tool that need not close.
    #[must_use]
    pub fn of_solid(body: &EditSolid) -> Self {
        Self {
            solid: body.solid.clone(),
        }
    }

    /// The faces of an exact body, such as the sheet that a path sweeps.
    pub fn of_model(model: &Model, body: BodyId, dec: &mut Decider) -> Result<Self, Refusal> {
        let origin = |face| model.face_origins(face).to_vec();
        let solid = taken::sheet(model, body, &origin, dec)?;
        Ok(Self { solid })
    }

    /// Chosen faces of a solid, as they are. They carry `cut`.
    pub fn of_faces(
        body: &EditSolid,
        faces: &[FaceRef],
        cut: &[Origin],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let own = &body.solid;
        let mut solid = Solid {
            vertices: own.vertices.clone(),
            edges: own.edges.clone(),
            ..Solid::default()
        };
        for face in chosen(&Read::new(own, dec)?, faces)? {
            let mut face = own.faces[face].clone();
            face.origins = cut.to_vec();
            face.body = 0;
            solid.faces.push(face);
        }
        solid.compact();
        Ok(Self { solid })
    }
}

/// How far past the solid the block goes, as a share of the solid's size.
const PAST: f64 = 0.1;

/// The block that stands on a plane, on the side its normal points to, and
/// holds what a box has there. Its face in the plane carries `cut`.
pub(super) fn half_space(
    point: V,
    normal: V,
    bounds: &Bounds,
    cut: &[Origin],
) -> Result<Solid, Refusal> {
    let zero = || refuse("split.zero-normal", "the plane needs a direction");
    let f = Frame::new(point, normal, None).ok_or_else(zero)?;
    let mut own = Bounds::EMPTY;
    for corner in bounds.corners() {
        own.take([
            dot(sub(corner, point), f.x),
            dot(sub(corner, point), f.y),
            dot(sub(corner, point), f.z),
        ]);
    }
    let past = 1.0 + PAST * bounds.size();
    let own = own.grown(past);
    let high = own.high[2].max(past);
    let at = |[x, y]: [f64; 2], h: f64| along(along(along(point, f.x, x), f.y, y), f.z, h);
    let outline = [
        [own.low[0], own.low[1]],
        [own.high[0], own.low[1]],
        [own.high[0], own.high[1]],
        [own.low[0], own.high[1]],
    ];
    let ends = [0.0, high].map(|h| outline.iter().map(|q| at(*q, h)).collect());
    let mut block = prism(&ends).ok_or_else(zero)?;
    block.faces[0].origins = cut.to_vec();
    Ok(block)
}

impl EditSolid {
    /// The part of the body on one side of a plane: the side its normal points
    /// to where `above`, and the other side where not. The faces in the plane
    /// carry `cut`. A plane beside the body leaves all of it or nothing, and
    /// nothing is refused with `tolerant.empty`.
    pub fn split_by_plane(
        &self,
        point: [f64; 3],
        normal: [f64; 3],
        above: bool,
        cut: &[Origin],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let [low, high] = self.bounds(dec)?;
        let block = Self {
            solid: half_space(point, normal, &Bounds { low, high }, cut)?,
            kept: None,
            copies: None,
        };
        let kind = if above {
            Kind::Intersect
        } else {
            Kind::Subtract
        };
        self.boolean(&block, kind, dec)
    }

    /// The part of the body on one side of a sheet: what its normals point into
    /// where `above`, and the rest where not. The sheet has to cut through every
    /// lump of the body.
    pub fn split_by_sheet(
        &self,
        sheet: &EditSheet,
        above: bool,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let [front, back] = halves(&self.solid, &sheet.solid, dec)?;
        let (mut solid, other) = if above { (front, back) } else { (back, front) };
        if solid.faces.is_empty() {
            return Err(refuse(
                "tolerant.empty",
                "nothing of the body is on that side of the sheet",
            ));
        }
        solid.name.clone_from(&self.solid.name);
        let kept = gate::judge_half([self.input(), (&other).into()], &sheet.solid, &solid, dec)?;
        Ok(Self {
            solid,
            kept: kept.map(Arc::new),
            copies: None,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tolerant::edit::boolean::boolean;
    use crate::tolerant::edit::drill::{DrillBand, solid};

    fn rod(at: V, way: V, radius: f64, long: f64) -> Solid {
        let band = DrillBand {
            depth: [0.0, long],
            radius: [radius, radius],
            wall: Vec::new(),
            end: Vec::new(),
        };
        solid(at, way, &[band]).unwrap()
    }

    /// A sheet square to x, wider than the bodies here.
    fn sheet(x: f64) -> Solid {
        let mut sheet = rod([x, 0.0, 0.0], [1.0, 0.0, 0.0], 50.0, 1.0);
        sheet.faces.truncate(1);
        sheet.compact();
        sheet
    }

    #[test]
    fn a_half_that_is_wrong_in_any_way_is_refused() {
        let dec = &mut Decider::default();
        // A rod with a round hollow on each side of the cut.
        let mut body = rod([-20.0, 0.0, 0.0], [1.0, 0.0, 0.0], 8.0, 40.0);
        for x in [-10.0, 7.0] {
            let hollow = rod([x, 0.0, -3.0], [0.0, 0.0, 1.0], 2.0, 6.0);
            body = boolean(&body, &hollow, Kind::Subtract, dec).unwrap();
        }
        let cut = sheet(0.0);
        let [front, back] = halves(&body, &cut, dec).unwrap();
        // The sheet's face looks back along x.
        let right = gate::judge_half([(&body).into(), (&back).into()], &cut, &front, dec);
        assert!(right.is_ok(), "{right:?}");
        let mut filled = front.clone();
        let hollow = filled.shells().into_iter().min_by_key(Vec::len).unwrap();
        let mut at = 0..filled.faces.len();
        filled
            .faces
            .retain(|_| !hollow.contains(&at.next().unwrap()));
        filled.compact();
        let [short, _] = halves(&body, &sheet(-0.01), dec).unwrap();
        for (name, wrong) in [
            ("the other half", &back),
            ("all of the body", &body),
            ("a half without its hollow", &filled),
            ("a half cut 0.01 mm beside the sheet", &short),
        ] {
            let judged = gate::judge_half([(&body).into(), (&back).into()], &cut, wrong, dec);
            assert!(judged.is_err(), "{name} was taken");
        }
    }
}
