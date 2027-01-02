//! The steps of a body that start in an operation's own file: each takes the working solid
//! out of its handle, runs the operation, and gives a handle back.

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{FaceRef, Origin, OriginPattern, Role};
use catallax_topology::{BodyId, Model};

use std::sync::Arc;

use super::boolean::{self, Kind, halves};
use super::geom::{Bounds, Surface, unit};
use super::level::{self, chosen};
use super::mark::marks;
use super::solid::{Read, Solid, refuse};
use super::split::half_space;
use super::start::{HoleStart, find, front};
use super::unroll::{Sketch, pad};
use super::upto::{Lines, curved, defined, flat, one_plane};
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

impl EditSolid {
    /// How far the tool of a hole may go above its placement point: `radius`
    /// is that of its mouth.
    pub fn hole_start(
        &self,
        point: [f64; 3],
        direction: [f64; 3],
        radius: f64,
        dec: &mut Decider,
    ) -> Result<HoleStart, Refusal> {
        find(&self.solid, point, direction, radius, dec)
    }

    /// A drill without what lies in front of a leaning start plane above its
    /// placement point. The faces it starts with carry `start`.
    pub fn drill_behind(
        &self,
        point: [f64; 3],
        direction: [f64; 3],
        plane: [[f64; 3]; 2],
        [wide, high]: [f64; 2],
        start: &[Origin],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let [on, normal] = plane;
        let Some(mut front) = front(point, direction, (on, normal), wide, high) else {
            return Ok(self.clone());
        };
        for face in front.faces_mut() {
            face.origins = start.to_vec();
        }
        Ok(Self {
            solid: boolean::boolean(&self.solid, &front, Kind::Subtract, dec)?,
            kept: None,
            copies: None,
        })
    }
}

impl EditSolid {
    /// The pad that a sketch makes on the one cylinder or cone face that a
    /// pattern names, from `from` to `to` off the face, away from the material.
    /// `None` where the face is neither.
    pub fn wrapped_pad(
        &self,
        pattern: &OriginPattern,
        sketch: &Sketch<'_>,
        [from, to]: [f64; 2],
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        let mut given = self.solid.clone();
        level::joined(&mut given);
        let mut named = given.faces().iter().enumerate().filter(|(_, face)| {
            let origins = face.origins.iter();
            origins.into_iter().any(|origin| pattern.matches(origin))
        });
        let (Some((index, face)), None) = (named.next(), named.next()) else {
            return Err(refuse(
                "wrap.face",
                "the wrap's face pattern must match exactly one face of the body",
            ));
        };
        let read = Read::new(&given, dec)?;
        let (frame, radius, slope) = match &*face.surface {
            Surface::Cylinder { f, r } => (*f, *r, 0.0),
            Surface::Cone { f, r, slope } => (*f, *r, *slope),
            _ => return Ok(None),
        };
        let solid = pad(
            &read,
            index,
            (frame, radius, slope),
            sketch,
            [from, to],
            dec,
        )?;
        Ok(Some(Self {
            solid,
            kept: None,
            copies: None,
        }))
    }
}

impl EditSolid {
    /// A profile swept until it comes to the faces of this body that `limit`
    /// names. `sweep` is the profile swept along `way` past all of the body, and
    /// its faces in the plane of the profile have the role `start`. The faces
    /// that end the result carry `end`.
    pub fn sweep_up_to(
        &self,
        limit: &FaceRef,
        sweep: &Self,
        way: [f64; 3],
        end: &[Origin],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let body = Read::new(&self.solid, dec)?;
        let faces: Vec<usize> = chosen(&body, std::slice::from_ref(limit))?
            .into_iter()
            .collect();
        let whole = Read::new(&sweep.solid, dec)?;
        let starts: Vec<usize> = (0..sweep.solid.faces().len())
            .filter(|face| {
                let mut own = sweep.solid.faces()[*face].origins.iter();
                own.any(|own| own.role == Role::Start)
            })
            .collect();
        let start = starts
            .first()
            .and_then(|face| sweep.solid.faces()[*face].surface.plane_frame());
        let (Some(start), Some(way)) = (start, unit(way)) else {
            return Err(refuse(
                "extrude.zero-direction",
                "a sweep needs a flat profile and a direction",
            ));
        };
        let loose = faces
            .iter()
            .flat_map(|face| self.solid.faces()[*face].loops.iter().flatten())
            .map(|u| self.solid.edges()[u.edge].tol)
            .fold(0.0, f64::max);
        let lines = Lines {
            body: &body,
            plane: (start.o, start.z),
            faces,
            sweep: &whole,
            starts,
            way,
            loose,
        };
        let made = match one_plane(&body, &lines.faces) {
            Some(plane) => flat(&lines, plane, end, dec).and_then(|(solid, block)| {
                let sweep = lines.sweep.solid;
                let (_, kept) = gate::judge(&[sweep, &block], Kind::Intersect, Some(&solid), dec)?;
                Ok(Self {
                    solid,
                    kept: kept.map(Arc::new),
                    copies: None,
                })
            }),
            None => curved(&lines, end, dec).and_then(|solid| {
                let sweep = lines.sweep.solid;
                let (_, kept, back) = gate::judge_read(&[sweep], Kind::Unite, Some(&solid), dec)?;
                defined(&lines, back.as_ref().unwrap_or(&solid), dec)?;
                Ok(Self {
                    solid,
                    kept: kept.map(Arc::new),
                    copies: None,
                })
            }),
        };
        body.charge(dec)?;
        whole.charge(dec)?;
        made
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
