//! A body of an opened STEP file, drawn with the names its file has for faces and edges.
use catallax_import::sha256_hex;
use catallax_import::tolerant::opened::{OpenedStep, open_step_placed};
use catallax_mesh::{
    PreviewEdge, PreviewFace, PreviewMesh, PreviewOmission, PreviewOptions, Triangle, preview_body,
};
use catallax_numbers::{Decider, Refusal, with_operation_budget};
use catallax_recipe::{Pose, StepId};
use catallax_topology::{BodyId, Model};

pub type Named = PreviewMesh<String, String>;

pub fn of_opened(
    opened: &OpenedStep,
    body: usize,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Named, Refusal> {
    let solid = opened.solid(body, dec)?;
    Ok(preview_body(&solid.model, solid.body, options, dec)?.named(solid))
}

/// Opens a file with no work left for a proof, so that its bodies stay as they were read.
#[allow(dead_code)]
pub fn unproved(source: &[u8]) -> OpenedStep {
    unproved_at(source, &Pose::identity())
}

/// [`unproved`] with the file moved first.
#[allow(dead_code)]
pub fn unproved_at(source: &[u8], pose: &Pose) -> OpenedStep {
    let (digest, step) = (sha256_hex(source), StepId::new("part").unwrap());
    let open = |allowance| {
        let dec = &mut Decider::default();
        let open = || open_step_placed(source, &digest, &step, Default::default(), pose, dec);
        with_operation_budget(allowance, open).0.unwrap()
    };
    let whole = open(20_000_000);
    open(whole.read_work_used() + whole.native_admission_work_used() + 50)
}

/// A body of a model, drawn with its handles spelled as names.
#[allow(dead_code)]
pub fn of_model(
    model: &Model,
    body: BodyId,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Named, Refusal> {
    let drawn = preview_body(model, body, options, dec)?;
    let name = |face| format!("{face:?}");
    let edge_name = |edge| format!("{edge:?}");
    Ok(PreviewMesh {
        positions: drawn.positions,
        triangles: (drawn.triangles.into_iter())
            .map(|triangle| Triangle {
                vertices: triangle.vertices,
                face: name(triangle.face),
            })
            .collect(),
        faces: (drawn.faces.into_iter())
            .map(|face| PreviewFace {
                face: name(face.face),
                triangles: face.triangles,
            })
            .collect(),
        edges: (drawn.edges.into_iter())
            .map(|edge| PreviewEdge {
                edge: edge_name(edge.edge),
                vertices: edge.vertices,
            })
            .collect(),
        omitted: (drawn.omitted.into_iter())
            .map(|part| match part {
                PreviewOmission::Face { face, reason } => PreviewOmission::Face {
                    face: name(face),
                    reason,
                },
                PreviewOmission::Edge { edge, reason } => PreviewOmission::Edge {
                    edge: edge_name(edge),
                    reason,
                },
            })
            .collect(),
    })
}

/// The first body of a file that opens.
#[allow(dead_code)]
pub fn of_file(
    source: &[u8],
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Named, Refusal> {
    of_opened(&unproved(source), 0, options, dec)
}
