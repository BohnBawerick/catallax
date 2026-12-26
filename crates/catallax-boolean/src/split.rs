//! Imprint and split as user operations. An imprint keeps the target's
//! material and adds the edges where a tool meets its boundary; a split cuts
//! the target into the parts inside and outside a tool solid.

use std::collections::BTreeSet;

use catallax_numbers::{Answered, Decider, MarkLog, Rational, Refusal};
use catallax_recipe::Origin;
use catallax_shapes::{Pose, RVector3, Rotation};
use catallax_topology::{Body, BodyId, BodyKind, FaceId, Loop, Lump, Model, Shell};

use crate::geometry::{natural_ends, refusal};
use crate::{
    BoolOp, BooleanAnswer, BooleanRefusal, Stage, StageRecord, StageReport, TOLERANT_PARTICIPANT,
    boolean, fit_marked, intersect, statistics_delta,
};

/// The two parts of a split target.
#[derive(Clone, Debug)]
pub struct SplitAnswer {
    /// The target's material inside the tool: their intersection.
    pub inside: BodyId,
    /// The target's material outside the tool: the target minus the tool.
    pub outside: BodyId,
    /// Marks of the intersection followed by those of the difference.
    pub marks: MarkLog,
    /// Stage records of the intersection followed by those of the difference.
    pub report: StageReport,
}

struct Stages<'a> {
    dec: &'a mut Decider,
    report: StageReport,
    marks: MarkLog,
}

impl Stages<'_> {
    fn run<T>(
        &mut self,
        stage: Stage,
        operation: impl FnOnce(&mut Decider) -> Answered<T>,
    ) -> Result<T, BooleanRefusal> {
        let before = self.dec.stats().clone();
        let answer = operation(self.dec).map_err(|refusal| BooleanRefusal { stage, refusal })?;
        self.report.stages.push(StageRecord {
            stage,
            stats: statistics_delta(&before, self.dec.stats()),
            marks: answer.marks.len(),
        });
        self.marks.extend(&answer.marks);
        Ok(answer.value)
    }
}

fn refused(code: &'static str, detail: &str) -> BooleanRefusal {
    BooleanRefusal {
        stage: Stage::Intersect,
        refusal: refusal(code, detail),
    }
}

pub(crate) fn exact_operands(model: &Model, bodies: [BodyId; 2]) -> Result<(), BooleanRefusal> {
    if let Some((body, entity)) = bodies
        .into_iter()
        .find_map(|body| Some((body, model.tolerant_entity(body)?)))
    {
        return Err(refused(
            TOLERANT_PARTICIPANT,
            &format!(
                "{entity} of body {body:?} stores a tolerance; imprint and split take exact entities only"
            ),
        ));
    }
    Ok(())
}

/// Adds a body with the target's material whose faces are cut where the
/// tool meets them.
///
/// A wire tool imprints its curves. Each curve must lie on the target's
/// boundary, and each of its ends must lie on a face boundary or continue as
/// another tool curve, so that every new edge divides a face. A solid tool
/// imprints the curves where its boundary meets the target's boundary; a
/// solid tool proved apart from the target imprints nothing. A surface
/// body, a sheet, imprints the curves where its faces meet the target's
/// boundary; each must divide the face it lies on, so a sheet whose edge
/// ends a curve inside a face refuses with `boolean.imprint-slit`. An
/// empty tool imprints nothing, and an empty target stays empty. Pieces
/// keep their face's surface, sense and origins; no boundary between two
/// pieces is removed.
pub fn imprint_body(
    model: &mut Model,
    target: BodyId,
    tool: BodyId,
    dec: &mut Decider,
) -> Result<BooleanAnswer, BooleanRefusal> {
    if !matches!(model.body(target).kind, BodyKind::Solid | BodyKind::Empty) {
        return Err(refused("boolean.not-solid", "imprint target is not solid"));
    }
    if target == tool {
        return Err(refused(
            "boolean.imprint-tool-kind",
            "a body cannot imprint itself",
        ));
    }
    exact_operands(model, [target, tool])?;
    let [target, tool] = crate::share_walls(model, [target, tool], dec)?
        .map_or([target, tool], |shared| shared.bodies);
    let mut operand_marks = model.body(target).marks.clone();
    operand_marks.extend(&model.body(tool).marks);
    if [target, tool]
        .iter()
        .any(|body| model.body(*body).kind == BodyKind::Empty)
    {
        return Ok(unchanged(model, target, operand_marks));
    }
    if model.body(tool).kind != BodyKind::Solid {
        return imprinted(model, target, tool, None, operand_marks, dec, &mut None);
    }
    // Appending is all an imprint does, so this snapshot shares the history.
    let snapshot = model.clone();
    let mut apart_proof = None;
    let refusal = match imprinted(
        model,
        target,
        tool,
        None,
        operand_marks.clone(),
        dec,
        &mut apart_proof,
    ) {
        Ok(answer) => return Ok(answer),
        Err(refusal) => refusal,
    };
    if !apart_proof.is_some_and(|proof| proof.matches(target, tool))
        && !crate::trim_bounds::TrimBounds::for_bodies(&snapshot, target, tool)
            .bodies_apart(&snapshot, target, tool, dec)
    {
        return Err(refusal);
    }
    *model = snapshot;
    Ok(unchanged(model, target, operand_marks))
}

/// [`imprint_body`] with a sheet, a surface body, for the tool, cutting
/// only the listed faces of the target. Each listed face is cut where the
/// sheet meets it; the other faces keep their interiors, and only their
/// boundary edges are split where a cut ends on them. This is how a curve
/// projected along a direction lands on the faces a user picks: the sheet
/// is the curve swept along the direction. Every cut must divide the face it
/// lies on, as for [`imprint_body`]. A listed face that is not the
/// target's refuses with `boolean.imprint-face`.
pub fn imprint_faces(
    model: &mut Model,
    target: BodyId,
    faces: &[FaceId],
    tool: BodyId,
    dec: &mut Decider,
) -> Result<BooleanAnswer, BooleanRefusal> {
    if model.body(target).kind != BodyKind::Solid {
        return Err(refused("boolean.not-solid", "imprint target is not solid"));
    }
    if model.body(tool).kind != BodyKind::Surface {
        return Err(refused(
            "boolean.imprint-tool-kind",
            "only a sheet imprints chosen faces",
        ));
    }
    let own: BTreeSet<FaceId> = model.faces_of_body(target).into_iter().collect();
    if faces.iter().any(|face| !own.contains(face)) {
        return Err(refused(
            "boolean.imprint-face",
            "a chosen face is not a face of the target",
        ));
    }
    exact_operands(model, [target, tool])?;
    let mut faces = faces.to_vec();
    let mut bodies = [target, tool];
    if let Some(shared) = crate::share_walls(model, bodies, dec)? {
        bodies = shared.bodies;
        for (copy, source) in shared.faces {
            for face in faces.iter_mut().filter(|face| **face == source) {
                *face = copy;
            }
        }
    }
    let [target, tool] = bodies;
    let mut operand_marks = model.body(target).marks.clone();
    operand_marks.extend(&model.body(tool).marks);
    imprinted(
        model,
        target,
        tool,
        Some(&faces),
        operand_marks,
        dec,
        &mut None,
    )
}

/// A copy of the target with the operands' marks.
fn unchanged(model: &mut Model, target: BodyId, operand_marks: MarkLog) -> BooleanAnswer {
    let body = model.add_body(Body {
        marks: operand_marks.clone(),
        ..model.body(target).clone()
    });
    let (body, marks) = fit_marked(model, body, operand_marks);
    BooleanAnswer {
        body,
        marks,
        report: StageReport::default(),
    }
}

fn imprinted(
    model: &mut Model,
    target: BodyId,
    tool: BodyId,
    faces: Option<&[FaceId]>,
    operand_marks: MarkLog,
    dec: &mut Decider,
    apart_proof: &mut Option<crate::trim_bounds::BodyApartProof>,
) -> Result<BooleanAnswer, BooleanRefusal> {
    let mut stages = Stages {
        dec,
        report: StageReport::default(),
        marks: MarkLog::new(),
    };
    let (pieces, owners) = match model.body(tool).kind {
        BodyKind::Wire => {
            let mut edges = BTreeSet::new();
            let mut arcs = Vec::new();
            for wire in &model.body(tool).wires {
                for &coedge in &wire.coedges {
                    let edge = model.coedge(coedge).edge;
                    if edges.insert(edge) {
                        let (start, end) = natural_ends(model, edge);
                        arcs.push((model.edge(edge).curve, start, end));
                    }
                }
            }
            let graph = stages.run(Stage::Intersect, |dec| {
                crate::graph::curve_arcs(model, target, &arcs, dec)
            })?;
            let faces = model.faces_of_body(target);
            let (imprinted, owners) = stages.run(Stage::Imprint, |dec| {
                crate::imprinting::arrangement(model, &graph, &faces, dec)
            })?;
            (imprinted.first, owners)
        }
        BodyKind::Solid => {
            let graph = stages.run(Stage::Intersect, |dec| intersect(model, target, tool, dec))?;
            let mut sources = crate::imprinting::ImprintSources::default();
            let imprinted = stages.run(Stage::Imprint, |dec| {
                crate::stages::imprint_for_boolean(
                    model,
                    &graph,
                    dec,
                    apart_proof,
                    Some(&mut sources),
                )
            })?;
            let owners = imprinted
                .first
                .iter()
                .map(|piece| (*piece, sources.faces[piece]))
                .collect();
            (imprinted.first, owners)
        }
        BodyKind::Surface => {
            let free = stages.run(Stage::Intersect, |dec| {
                crate::graph::sheet_free_edges(model, target, tool, dec)
                    .map(catallax_numbers::Answer::exact)
            })?;
            if free
                .inside_faces
                .iter()
                .any(|face| faces.is_none_or(|chosen| chosen.contains(face)))
            {
                return Err(refused(
                    "boolean.imprint-open-end",
                    "an edge of the sheet ends a cut inside a face, so the cut divides nothing",
                ));
            }
            let graph = stages.run(Stage::Intersect, |dec| {
                crate::graph::sheet_section(model, target, tool, faces, dec)
            })?;
            let mut sources = crate::imprinting::ImprintSources::default();
            let imprinted = stages.run(Stage::Imprint, |dec| {
                crate::stages::imprint_for_boolean(
                    model,
                    &graph,
                    dec,
                    &mut None,
                    Some(&mut sources),
                )
            })?;
            let owners = imprinted
                .first
                .iter()
                .map(|piece| (*piece, sources.faces[piece]))
                .collect();
            (imprinted.first, owners)
        }
        _ => {
            return Err(refused(
                "boolean.imprint-tool-kind",
                "imprint takes a wire, solid, surface or empty tool",
            ));
        }
    };
    slit_free(model, &pieces)?;
    let marks = stages.marks.clone();
    let body = stages.run(Stage::Sew, |dec| {
        crate::sewing::sew_pieces(model, target, &pieces, &owners, marks, dec)
    })?;
    let mut marks = stages.marks;
    marks.extend(&operand_marks);
    let (body, marks) = fit_marked(model, body, marks);
    Ok(BooleanAnswer {
        body,
        marks,
        report: stages.report,
    })
}

/// A new edge with the same piece on both sides divides nothing.
fn slit_free(model: &Model, pieces: &[FaceId]) -> Result<(), BooleanRefusal> {
    for &piece in pieces {
        let mut seen = BTreeSet::new();
        for &lp in &model.face(piece).loops {
            if let Loop::Coedges(coedges) = model.loop_(lp) {
                for &coedge in coedges {
                    if !seen.insert(model.coedge(coedge).edge) {
                        return Err(BooleanRefusal {
                            stage: Stage::Imprint,
                            refusal: refusal(
                                "boolean.imprint-slit",
                                "a tool curve has the same face piece on both sides",
                            ),
                        });
                    }
                }
            }
        }
    }
    Ok(())
}

/// Adds the parts of the target inside and outside a tool solid. The parts
/// are the bodies [`boolean`] gives for the intersection and the
/// difference. Either part may be empty.
pub fn split_body(
    model: &mut Model,
    target: BodyId,
    tool: BodyId,
    dec: &mut Decider,
) -> Result<SplitAnswer, BooleanRefusal> {
    for body in [target, tool] {
        if model.body(body).kind != BodyKind::Solid {
            return Err(refused("boolean.not-solid", "split operands must be solid"));
        }
    }
    if target == tool {
        return Err(refused("boolean.split-tool", "a body cannot split itself"));
    }
    exact_operands(model, [target, tool])?;
    let inside = boolean(model, target, tool, BoolOp::Intersect, dec)?;
    let outside = boolean(model, target, tool, BoolOp::Subtract, dec)?;
    let mut marks = inside.marks;
    marks.extend(&outside.marks);
    let mut report = inside.report;
    report.stages.extend(outside.report.stages);
    Ok(SplitAnswer {
        inside: inside.body,
        outside: outside.body,
        marks,
        report,
    })
}

/// A block holding every point within `bound` of the origin on the side of
/// `plane`'s local `z = 0` plane that its local `+z` points to, and the
/// block's face on that plane, which carries `cut` as its origins. No point
/// within `bound` of the origin lies on any other face of the block.
pub fn half_space(
    model: &mut Model,
    plane: &Pose,
    bound: &Rational,
    cut: Vec<Origin>,
) -> Result<(BodyId, FaceId), Refusal> {
    let origin = plane.translation.rational_components().ok_or_else(|| {
        refusal(
            "boolean.split-plane",
            "a split plane needs a rational origin",
        )
    })?;
    // Every point within the bound lies within `reach` of the plane's origin.
    let reach = bound.abs() + origin.iter().fold(Rational::one(), |sum, x| sum + x.abs());
    let twice = &reach + &reach;
    let local = Pose::from_rational(
        Rotation::identity(),
        RVector3::new(-reach.clone(), -reach.clone(), Rational::zero()),
    )
    .then(plane);
    let raw = catallax_topology::block(model, [twice.clone(), twice, reach], &local)?;
    // The block builder lists the local `z` minimum face fifth.
    let mut cut_face = None;
    let faces: Vec<FaceId> = model
        .faces_of_body(raw)
        .into_iter()
        .enumerate()
        .map(|(index, old)| {
            let face = model.face(old).clone();
            let origins = if index == 4 { cut.clone() } else { Vec::new() };
            let new = model.add_named_face(face, origins);
            if index == 4 {
                cut_face = Some(new);
            }
            new
        })
        .collect();
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    Ok((body, cut_face.expect("a block has six faces")))
}

/// Splits the target by a plane: `inside` is the part on the side the
/// plane's local `+z` points to, `outside` the rest. The plane is
/// `plane`'s local `z = 0` plane, with a rational origin.
pub fn split_by_plane(
    model: &mut Model,
    target: BodyId,
    plane: &Pose,
    dec: &mut Decider,
) -> Result<SplitAnswer, BooleanRefusal> {
    if model.body(target).kind != BodyKind::Solid {
        return Err(refused("boolean.not-solid", "split target is not solid"));
    }
    let bound = crate::bounds::body_box(model, target, dec)
        .map_err(|refusal| BooleanRefusal {
            stage: Stage::Intersect,
            refusal,
        })?
        .ok_or_else(|| refused("boolean.split-plane", "the target has no bounded box"))?
        .iter()
        .fold(Rational::zero(), |sum, axis| {
            sum + axis.lo().abs().max(axis.hi().abs())
        });
    let (tool, _) =
        half_space(model, plane, &bound, Vec::new()).map_err(|refusal| BooleanRefusal {
            stage: Stage::Intersect,
            refusal,
        })?;
    split_body(model, target, tool, dec)
}
