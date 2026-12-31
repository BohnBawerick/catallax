//! A body of an opened STEP file, drawn with the names its file has for faces and edges.
use catallax_import::{sha256_hex, tolerant};
use catallax_mesh::{
    PreviewEdge, PreviewFace, PreviewMesh, PreviewOmission, PreviewOptions, Triangle, preview_body,
};
use catallax_numbers::{Decider, Refusal};
use catallax_topology::{BodyId, Model};
use tolerant::admission::{TolerantImport, import_step};

pub type Named = PreviewMesh<String, String>;

pub fn of_opened(
    import: &TolerantImport,
    body: usize,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Named, Refusal> {
    let filled = import.filled_to_draw(body, dec)?;
    Ok(preview_body(&filled.model, filled.body, options, dec)?.named(&filled))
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
    let import = import_step(source, &sha256_hex(source), Default::default(), dec).unwrap();
    of_opened(&import, 0, options, dec)
}
