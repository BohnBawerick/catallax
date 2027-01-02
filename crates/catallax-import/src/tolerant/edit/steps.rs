//! The steps of a body that start in an operation's own file: each takes the working solid
//! out of its handle, runs the operation, and gives a handle back.

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{FaceRef, Origin};
use catallax_topology::{BodyId, Model};

use std::sync::Arc;

use super::boolean::{Kind, halves};
use super::geom::Bounds;
use super::level::chosen;
use super::mark::marks;
use super::solid::{Read, Solid, refuse};
use super::split::half_space;
use super::{EditSolid, gate, taken};

/// Faces that need not close, to part a solid with. Their normals point to its
/// front.
#[derive(Clone, Debug)]
pub struct EditSheet {
    solid: Solid,
}

impl EditSheet {
    /// The sheet's faces, as the tool of a cut.
    pub(super) fn solid(&self) -> &Solid {
        &self.solid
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
        let mut solid = Solid::of(own.vertices().to_vec(), own.edges().to_vec(), Vec::new());
        for face in chosen(&Read::new(own, dec)?, faces)? {
            let mut face = own.faces()[face].clone();
            face.origins = cut.to_vec();
            face.body = 0;
            solid.faces_mut().push(face);
        }
        solid.compact();
        Ok(Self { solid })
    }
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
        if solid.faces().is_empty() {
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

impl EditSolid {
    /// The body with its faces cut along the curves of a wire that lies on them.
    pub fn imprint_wire(
        &self,
        model: &Model,
        wire: BodyId,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let read = Read::new(&self.solid, dec)?;
        let pieces = taken::wire(model, wire, dec)?;
        let (sheet, touched) = marks(&read, pieces, dec)?;
        let tool = Self {
            solid: sheet,
            kept: None,
            copies: None,
        };
        self.imprint_only(&tool, &touched, dec)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tolerant::edit::boolean::boolean;
    use crate::tolerant::edit::drill::{DrillBand, solid};
    use crate::tolerant::edit::geom::V;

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
        sheet.faces_mut().truncate(1);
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
        let mut at = 0..filled.faces().len();
        filled
            .faces_mut()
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
