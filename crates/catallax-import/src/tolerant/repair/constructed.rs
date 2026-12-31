//! Sews faces that were made here, as those of a file are sewn.

use super::*;
use crate::tolerant::ToleranceOptions;
use catallax_numbers::Sign;

/// Faces after sewing.
pub(crate) struct Sewn {
    pub draft: Draft,
    pub changes: Vec<Change>,
    /// What keeps them from being one closed solid.
    pub issues: Vec<Issue>,
}

pub(crate) fn sew(
    name: &str,
    faces: &[crate::Face],
    options: ToleranceOptions,
    dec: &mut Decider,
) -> Result<Sewn, Error> {
    if name.is_empty() || faces.is_empty() {
        return Err(failure(
            "surface.sew-input",
            "a constructed surface set needs a name and faces",
        ));
    }
    if options.initial_mm.sign() == Sign::Negative
        || options.maximum_mm.sign() != Sign::Positive
        || options.initial_mm > options.maximum_mm
    {
        return Err(failure(
            "surface.sew-tolerance",
            "initial tolerance must lie between zero and the positive sewing cap",
        ));
    }
    dec.check_deadline()?;
    dec.charge_work(name.len() as u64 + faces.len() as u64)?;
    for face in faces {
        dec.charge_work(face.name.len() as u64 + face.loops.len() as u64)?;
        if matches!(face.surface, crate::Surface::Retained(_)) {
            return Err(failure(
                "surface.sew-carrier",
                "constructed faces need native carriers, not opaque imported entities",
            ));
        }
        charge_surface(&face.surface, dec)?;
        for boundary in &face.loops {
            dec.charge_work(1 + boundary.edges.len() as u64)?;
            if let Some(vertex) = &boundary.vertex {
                dec.charge_work(vertex.name.len() as u64)?;
                charge_vector(&vertex.point, dec)?;
            }
            for edge in &boundary.edges {
                dec.charge_work(
                    edge.edge.len() as u64
                        + edge.start.name.len() as u64
                        + edge.end.name.len() as u64,
                )?;
                if matches!(edge.curve, crate::Curve::Retained(_)) {
                    return Err(failure(
                        "surface.sew-carrier",
                        "constructed edges need native carriers, not opaque imported entities",
                    ));
                }
                charge_curve(&edge.curve, dec)?;
                charge_vector(&edge.start.point, dec)?;
                charge_vector(&edge.end.point, dec)?;
            }
        }
    }
    let mut source = Draft::new(name, false, &options);
    source.shell(name, false, faces, dec)?;
    let mut draft = source.clone();
    let mut plan = Plan::default();
    sewing::sew(&mut draft, &mut plan, dec)?;
    wire::fix(&source, &mut draft, &mut plan, None, dec)?;
    checks::faces(&mut draft, &mut plan, dec)?;
    checks::shells(&mut draft, &mut plan, dec)?;
    checks::solid(&mut draft, &mut plan, dec)?;
    checks::source_geometry(&source, &draft, &plan, dec)?;
    dec.check_deadline()?;
    Ok(Sewn {
        draft,
        changes: plan.changes,
        issues: plan.issues,
    })
}
