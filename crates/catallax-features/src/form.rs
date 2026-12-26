//! A smooth closed body from a cage of flat faces.
//!
//! [`form_surface`] gives the spline faces in binary64 for drawing and
//! picking. A caller that moves points of one cage again and again keeps the
//! [`FormLayout`] and asks it for each picture.

use catallax_recipe::Cage;
use catallax_shapes::form::{CageFault, CageMirror, FormCage, FormLayout, FormSurface};

/// Reads a cage and checks that it is legal.
pub fn form_cage(cage: &Cage) -> Result<FormCage, CageFault> {
    let written = |detail: String| CageFault {
        code: "form.cage",
        detail,
        points: Vec::new(),
        faces: Vec::new(),
    };
    if cage.form != Cage::VERSION {
        return Err(written(format!(
            "this cage is written in version {} of the format, and version {} is known here",
            cage.form,
            Cage::VERSION
        )));
    }
    if cage
        .point_ids
        .iter()
        .chain(&cage.face_ids)
        .any(|id| *id >= cage.next_id)
    {
        return Err(written(
            "the cage's next number is one that is already in use".into(),
        ));
    }
    let mirrors: Vec<CageMirror> = cage
        .mirror
        .iter()
        .map(|mirror| CageMirror {
            axis: mirror.axis as usize,
            pairs: mirror.points.clone(),
        })
        .collect();
    FormCage::new(
        cage.points
            .iter()
            .map(|p| p.0.each_ref().map(|x| x.value().clone()))
            .collect(),
        cage.point_ids.clone(),
        cage.faces.clone(),
        cage.face_ids.clone(),
        &mirrors,
    )
}

/// The spline faces of a cage in binary64, one for each of its faces.
pub fn form_surface(cage: &Cage) -> Result<FormSurface, CageFault> {
    let cage = form_cage(cage)?;
    let points: Vec<[f64; 3]> = cage
        .points()
        .iter()
        .map(|p| p.each_ref().map(|x| x.to_f64_nearest()))
        .collect();
    Ok(FormLayout::new(&cage).surface(&points))
}
